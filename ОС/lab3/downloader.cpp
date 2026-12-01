#include <cerrno>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <poll.h>
#include <pthread.h>
#include <spawn.h>
#include <string>
#include <sys/eventfd.h>
#include <sys/syscall.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <vector>

extern char **environ;

class Logger {
public:
    explicit Logger(std::string path) : path_(std::move(path)) {}

    bool write(const std::string &message)
    {
        pthread_mutex_lock(&mutex_);
        std::ofstream log(path_, std::ios::app);
        if (!log) {
            pthread_mutex_unlock(&mutex_);
            std::cerr << "Не удалось открыть лог: " << path_ << '\n';
            return false;
        }

        const auto now = std::chrono::system_clock::now();
        const auto milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(
                                      now.time_since_epoch()) %
                                  1000;
        const std::time_t time = std::chrono::system_clock::to_time_t(now);
        std::tm local{};
        if (localtime_r(&time, &local) == nullptr) {
            pthread_mutex_unlock(&mutex_);
            std::cerr << "Не удалось получить время для записи лога\n";
            return false;
        }
        char timestamp[32];
        if (std::strftime(timestamp, sizeof(timestamp), "%F %T", &local) == 0) {
            pthread_mutex_unlock(&mutex_);
            std::cerr << "Не удалось отформатировать время для лога\n";
            return false;
        }
        log << timestamp << '.' << milliseconds.count() << " " << message << '\n';
        log.flush();
        const bool success = static_cast<bool>(log);
        pthread_mutex_unlock(&mutex_);
        if (!success) {
            std::cerr << "Ошибка записи в лог: " << path_ << '\n';
        }
        return success;
    }

private:
    std::string path_;
    pthread_mutex_t mutex_ = PTHREAD_MUTEX_INITIALIZER;
};

struct Worker {
    int event_fd = -1;
    std::string url;
    std::string destination;
    std::thread thread;
    bool finished = false;
};

static std::string extension_from_url(const std::string &url)
{
    const std::size_t end = url.find_first_of("?#");
    const std::string path = url.substr(0, end);
    const std::size_t slash = path.find_last_of('/');
    const std::size_t dot = path.find_last_of('.');
    if (dot == std::string::npos || (slash != std::string::npos && dot < slash) ||
        path.size() - dot > 11) {
        return ".img";
    }
    for (std::size_t i = dot + 1; i < path.size(); ++i) {
        if (!std::isalnum(static_cast<unsigned char>(path[i]))) {
            return ".img";
        }
    }
    return path.substr(dot);
}

static void log_operation(Logger &logger, const std::string &message)
{
    (void)logger.write(message);
}

static void download_worker(int event_fd, std::string url, std::string destination,
                            Logger *logger)
{
    const pid_t thread_id = static_cast<pid_t>(syscall(SYS_gettid));
    log_operation(*logger, "thread=" + std::to_string(thread_id) + " start url=" + url +
                               " output=" + destination);

    pid_t child = -1;
    char *const arguments[] = {
        const_cast<char *>("curl"), const_cast<char *>("--fail"),
        const_cast<char *>("--location"), const_cast<char *>("--silent"),
        const_cast<char *>("--show-error"), const_cast<char *>("--output"),
        destination.data(), url.data(), nullptr};
    const int spawn_error = posix_spawnp(&child, "curl", nullptr, nullptr, arguments, environ);
    int status = -1;
    if (spawn_error != 0) {
        log_operation(*logger, "thread=" + std::to_string(thread_id) +
                                   " spawn error=" + std::strerror(spawn_error));
    } else {
        log_operation(*logger, "thread=" + std::to_string(thread_id) +
                                   " curl process=" + std::to_string(child) + " started");
        pid_t waited;
        do {
            waited = waitpid(child, &status, 0);
        } while (waited == -1 && errno == EINTR);
        if (waited == -1) {
            log_operation(*logger, "thread=" + std::to_string(thread_id) +
                                       " waitpid error=" + std::strerror(errno));
            status = -1;
        }
    }

    const bool success = status != -1 && WIFEXITED(status) && WEXITSTATUS(status) == 0;
    log_operation(*logger, "thread=" + std::to_string(thread_id) +
                               (success ? " completed " : " failed ") + url);
    if (!success) {
        std::cerr << "Ошибка загрузки: " << url << '\n';
    }

    const std::uint64_t signal = 1;
    ssize_t written;
    do {
        written = ::write(event_fd, &signal, sizeof(signal));
    } while (written == -1 && errno == EINTR);
    if (written != static_cast<ssize_t>(sizeof(signal))) {
        std::cerr << "Не удалось послать событие завершения потока: "
                  << std::strerror(errno) << '\n';
        log_operation(*logger, "thread=" + std::to_string(thread_id) +
                                   " event signal error=" + std::strerror(errno));
    }
}

int main(int argc, char **argv)
{
    const std::filesystem::path output_directory = argc > 1 ? argv[1] : "downloads";
    const std::string log_path = argc > 2 ? argv[2] : "download.log";
    if (argc > 3) {
        std::cerr << "Использование: " << argv[0] << " [OUTPUT_DIRECTORY [LOG_FILE]]\n";
        return 2;
    }
    std::error_code error;
    std::filesystem::create_directories(output_directory, error);
    if (error) {
        std::cerr << "Не удалось создать каталог " << output_directory << ": "
                  << error.message() << '\n';
        return 1;
    }

    Logger logger(log_path);
    std::vector<Worker> workers;
    std::string url;
    std::cout << "Введите URL изображения (пустая строка — начать ожидание завершения):\n";
    while (std::getline(std::cin, url) && !url.empty()) {
        if (url.rfind("http://", 0) != 0 && url.rfind("https://", 0) != 0 &&
            url.rfind("file://", 0) != 0) {
            std::cerr << "Поддерживаются URL http://, https:// и file://\n";
            continue;
        }
        const std::string destination =
            (output_directory / ("image_" + std::to_string(workers.size() + 1) +
                                 extension_from_url(url)))
                .string();
        const int event_fd = eventfd(0, EFD_CLOEXEC);
        if (event_fd == -1) {
            std::cerr << "eventfd: " << std::strerror(errno) << '\n';
            return 1;
        }
        workers.push_back(Worker{event_fd, url, destination, {}, false});
        Worker &worker = workers.back();
        worker.thread = std::thread(download_worker, worker.event_fd, worker.url,
                                    worker.destination, &logger);
        std::cout << "Загрузка " << url << " запущена -> " << destination << '\n';
    }

    std::size_t remaining = workers.size();
    while (remaining > 0) {
        std::vector<pollfd> descriptors;
        std::vector<std::size_t> indexes;
        for (std::size_t i = 0; i < workers.size(); ++i) {
            if (!workers[i].finished) {
                descriptors.push_back(pollfd{workers[i].event_fd, POLLIN, 0});
                indexes.push_back(i);
            }
        }
        int ready;
        do {
            ready = poll(descriptors.data(), descriptors.size(), -1);
        } while (ready == -1 && errno == EINTR);
        if (ready == -1) {
            std::cerr << "poll: " << std::strerror(errno) << '\n';
            for (Worker &worker : workers) {
                if (worker.thread.joinable()) {
                    worker.thread.join();
                }
                close(worker.event_fd);
            }
            return 1;
        }
        for (std::size_t i = 0; i < descriptors.size(); ++i) {
            if ((descriptors[i].revents & POLLIN) == 0) {
                continue;
            }
            std::uint64_t signal = 0;
            ssize_t count;
            do {
                count = ::read(descriptors[i].fd, &signal, sizeof(signal));
            } while (count == -1 && errno == EINTR);
            if (count != static_cast<ssize_t>(sizeof(signal))) {
                std::cerr << "Ошибка чтения события: " << std::strerror(errno) << '\n';
                continue;
            }
            workers[indexes[i]].finished = true;
            --remaining;
            std::cout << "Получено событие завершения: "
                      << workers[indexes[i]].destination << '\n';
        }
    }

    for (Worker &worker : workers) {
        if (worker.thread.joinable()) {
            worker.thread.join();
        }
        if (close(worker.event_fd) == -1) {
            std::cerr << "close(eventfd): " << std::strerror(errno) << '\n';
            return 1;
        }
    }
    std::cout << "Загрузка завершена. Журнал: " << log_path << '\n';
    return 0;
}
