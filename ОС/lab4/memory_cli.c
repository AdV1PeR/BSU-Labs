#include "memory_manager.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void show_segments(const memory_manager *manager)
{
    printf("Физическая память: %zu байт; сегментов: %zu/%zu\n",
           manager->capacity, manager->segment_count, manager->segment_limit);
    for (size_t i = 0; i < manager->segment_count; ++i) {
        printf("id=%" PRIu64 " start=%zu size=%zu\n", manager->segments[i].id,
               manager->segments[i].start, manager->segments[i].size);
    }
}

int main(void)
{
    memory_manager manager;
    if (!memory_manager_init(&manager, 1024, 64)) {
        fprintf(stderr, "Не удалось инициализировать модель памяти\n");
        return 1;
    }
    for (;;) {
        printf("\nСегментная память: 1 выделить, 2 освободить, 3 записать, "
               "4 прочитать, 5 карта, 0 выход\n");
        printf("> ");
        int choice;
        if (scanf("%d", &choice) != 1) {
            break;
        }
        if (choice == 0) {
            break;
        }
        uint64_t id;
        size_t size;
        size_t offset;
        switch (choice) {
        case 1:
            printf("Размер сегмента: ");
            if (scanf("%zu", &size) != 1) {
                goto input_error;
            }
            if (memory_allocate(&manager, size, &id)) {
                printf("Выделен сегмент id=%" PRIu64 "\n", id);
            } else {
                puts("Выделение невозможно: нет подходящего непрерывного участка.");
            }
            break;
        case 2:
            printf("id сегмента: ");
            if (scanf("%" SCNu64, &id) != 1) {
                goto input_error;
            }
            puts(memory_release(&manager, id) ? "Сегмент освобождён." :
                                                "Сегмент не найден.");
            break;
        case 3: {
            char text[512];
            printf("id, смещение и текст без пробелов: ");
            if (scanf("%" SCNu64 "%zu %511s", &id, &offset, text) != 3) {
                goto input_error;
            }
            puts(memory_write(&manager, id, offset, text, strlen(text)) ?
                     "Записано." : "Запись за границами сегмента или id неверен.");
            break;
        }
        case 4: {
            char text[512];
            printf("id, смещение и число байт (1–511): ");
            if (scanf("%" SCNu64 "%zu%zu", &id, &offset, &size) != 3 ||
                size == 0 || size >= sizeof(text)) {
                goto input_error;
            }
            if (!memory_read(&manager, id, offset, text, size)) {
                puts("Чтение за границами сегмента или id неверен.");
            } else {
                printf("Данные: ");
                (void)fwrite(text, 1, size, stdout);
                putchar('\n');
            }
            break;
        }
        case 5:
            show_segments(&manager);
            break;
        default:
            puts("Неизвестная команда.");
            break;
        }
        continue;
input_error:
        fprintf(stderr, "Некорректный ввод.\n");
        memory_manager_destroy(&manager);
        return 2;
    }
    memory_manager_destroy(&manager);
    return 0;
}
