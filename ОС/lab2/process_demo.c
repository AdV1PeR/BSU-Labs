#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

static void print_process(const char *role)
{
    struct timespec now;
    struct tm local_time;
    char clock_text[16];

    if (clock_gettime(CLOCK_REALTIME, &now) == -1) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    if (localtime_r(&now.tv_sec, &local_time) == NULL ||
        strftime(clock_text, sizeof(clock_text), "%H:%M:%S", &local_time) == 0) {
        fprintf(stderr, "Не удалось получить текущее время\n");
        exit(EXIT_FAILURE);
    }
    printf("%s: pid=%ld ppid=%ld time=%s:%03ld\n", role, (long)getpid(),
           (long)getppid(), clock_text, now.tv_nsec / 1000000L);
}

static void child_work(const char *role)
{
    print_process(role);
    struct timespec delay = {.tv_sec = 0, .tv_nsec = 500000000L};
    while (nanosleep(&delay, &delay) == -1 && errno == EINTR) {
    }
    _exit(EXIT_SUCCESS);
}

int main(void)
{
    setvbuf(stdout, NULL, _IONBF, 0);
    print_process("Родитель");

    pid_t children[2];
    children[0] = fork();
    if (children[0] == -1) {
        perror("fork (первый потомок)");
        return EXIT_FAILURE;
    }
    if (children[0] == 0) {
        child_work("Первый потомок");
    }

    children[1] = fork();
    if (children[1] == -1) {
        perror("fork (второй потомок)");
        (void)waitpid(children[0], NULL, 0);
        return EXIT_FAILURE;
    }
    if (children[1] == 0) {
        child_work("Второй потомок");
    }

    int ps_status = system("ps -x");
    if (ps_status == -1) {
        perror("system");
    }

    for (size_t i = 0; i < 2; ++i) {
        int status;
        while (waitpid(children[i], &status, 0) == -1) {
            if (errno != EINTR) {
                perror("waitpid");
                return EXIT_FAILURE;
            }
        }
        if (!WIFEXITED(status) || WEXITSTATUS(status) != EXIT_SUCCESS) {
            fprintf(stderr, "Дочерний процесс %ld завершился с ошибкой\n",
                    (long)children[i]);
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}
