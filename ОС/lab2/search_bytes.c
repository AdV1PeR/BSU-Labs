#define _POSIX_C_SOURCE 200809L

#include <dirent.h>
#include <errno.h>
#include <limits.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

static unsigned char *build_prefix(const unsigned char *pattern, size_t length)
{
    unsigned char *prefix = calloc(length, sizeof(*prefix));
    if (prefix == NULL) {
        return NULL;
    }
    for (size_t i = 1, matched = 0; i < length; ++i) {
        while (matched > 0 && pattern[i] != pattern[matched]) {
            matched = prefix[matched - 1];
        }
        if (pattern[i] == pattern[matched]) {
            ++matched;
        }
        prefix[i] = (unsigned char)matched;
    }
    return prefix;
}

static int search_file(const char *path, const unsigned char *pattern,
                      size_t pattern_length, const unsigned char *prefix,
                      size_t *bytes_read, bool *found)
{
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        return -1;
    }

    unsigned char buffer[8192];
    size_t matched = 0;
    *bytes_read = 0;
    *found = false;
    size_t count;
    while ((count = fread(buffer, 1, sizeof(buffer), file)) > 0) {
        *bytes_read += count;
        for (size_t i = 0; i < count; ++i) {
            while (matched > 0 && buffer[i] != pattern[matched]) {
                matched = prefix[matched - 1];
            }
            if (buffer[i] == pattern[matched]) {
                ++matched;
            }
            if (matched == pattern_length) {
                *found = true;
                matched = prefix[matched - 1];
            }
        }
    }

    int result = ferror(file) ? -1 : 0;
    if (fclose(file) == EOF) {
        result = -1;
    }
    return result;
}

static bool parse_positive(const char *text, size_t *value)
{
    char *end = NULL;
    errno = 0;
    unsigned long parsed = strtoul(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || parsed == 0 ||
        parsed > (unsigned long)INT_MAX) {
        return false;
    }
    *value = (size_t)parsed;
    return true;
}

static int wait_one(void)
{
    int status;
    pid_t result;
    do {
        result = waitpid(-1, &status, 0);
    } while (result == -1 && errno == EINTR);
    if (result == -1) {
        perror("waitpid");
        return -1;
    }
    return WIFEXITED(status) && WEXITSTATUS(status) == EXIT_SUCCESS ? 0 : -1;
}

int main(int argc, char **argv)
{
    if (argc != 4) {
        fprintf(stderr, "Использование: %s DIRECTORY MAX_PROCESSES PATTERN\n", argv[0]);
        return EXIT_FAILURE;
    }

    size_t max_processes;
    size_t pattern_length = strlen(argv[3]);
    if (!parse_positive(argv[2], &max_processes) || pattern_length == 0 ||
        pattern_length >= 255) {
        fprintf(stderr, "N должно быть положительным, а длина шаблона — от 1 до 254 байт\n");
        return EXIT_FAILURE;
    }

    unsigned char *prefix = build_prefix((const unsigned char *)argv[3], pattern_length);
    if (prefix == NULL) {
        perror("calloc");
        return EXIT_FAILURE;
    }
    DIR *directory = opendir(argv[1]);
    if (directory == NULL) {
        perror(argv[1]);
        free(prefix);
        return EXIT_FAILURE;
    }

    size_t active = 0;
    size_t files_seen = 0;
    int failures = 0;
    struct dirent *entry;
    for (;;) {
        errno = 0;
        entry = readdir(directory);
        if (entry == NULL) {
            if (errno != 0) {
                perror("readdir");
                failures = 1;
            }
            break;
        }
        if (strcmp(entry->d_name, ".") == 0 || strcmp(entry->d_name, "..") == 0) {
            continue;
        }

        size_t path_length = strlen(argv[1]) + strlen(entry->d_name) + 2;
        char *path = malloc(path_length);
        if (path == NULL) {
            perror("malloc");
            failures = 1;
            break;
        }
        int written = snprintf(path, path_length, "%s/%s", argv[1], entry->d_name);
        struct stat info;
        if (written < 0 || (size_t)written >= path_length ||
            lstat(path, &info) == -1) {
            perror("Проверка файла");
            free(path);
            failures = 1;
            continue;
        }
        if (!S_ISREG(info.st_mode)) {
            free(path);
            continue;
        }
        ++files_seen;

        if (active == max_processes) {
            if (wait_one() == -1) {
                failures = 1;
            }
            --active;
        }
        pid_t child = fork();
        if (child == -1) {
            perror("fork");
            free(path);
            failures = 1;
            continue;
        }
        if (child == 0) {
            size_t bytes_read;
            bool found;
            int result = search_file(path, (const unsigned char *)argv[3],
                                     pattern_length, prefix, &bytes_read, &found);
            if (result == -1) {
                fprintf(stderr, "pid=%ld файл=%s: ошибка чтения: %s\n",
                        (long)getpid(), entry->d_name, strerror(errno));
                _exit(EXIT_FAILURE);
            }
            printf("pid=%ld файл=%s просмотрено=%zu результат=%s\n",
                   (long)getpid(), entry->d_name, bytes_read,
                   found ? "найдено" : "не найдено");
            (void)fflush(stdout);
            free(path);
            free(prefix);
            _exit(EXIT_SUCCESS);
        }
        ++active;
        free(path);
    }
    if (closedir(directory) == -1) {
        perror("closedir");
        failures = 1;
    }
    free(prefix);
    while (active > 0) {
        if (wait_one() == -1) {
            failures = 1;
        }
        --active;
    }
    printf("Обработано обычных файлов: %zu; максимум параллельных процессов: %zu\n",
           files_seen, max_processes);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
