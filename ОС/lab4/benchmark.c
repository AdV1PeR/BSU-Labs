#include "memory_manager.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    puts("fragments,inspected_segments,allocation_succeeded");
    for (size_t fragments = 10; fragments <= 500; fragments += 10) {
        const size_t capacity = fragments * 2;
        memory_manager manager;
        if (!memory_manager_init(&manager, capacity, capacity)) {
            fprintf(stderr, "Не удалось инициализировать тестовую память\n");
            return EXIT_FAILURE;
        }
        uint64_t *ids = calloc(capacity, sizeof(*ids));
        if (ids == NULL) {
            perror("calloc");
            memory_manager_destroy(&manager);
            return EXIT_FAILURE;
        }
        bool setup_ok = true;
        for (size_t i = 0; i < capacity; ++i) {
            if (!memory_allocate(&manager, 1, &ids[i])) {
                setup_ok = false;
                break;
            }
        }
        for (size_t i = 1; setup_ok && i < capacity; i += 2) {
            setup_ok = memory_release(&manager, ids[i]);
        }
        if (!setup_ok) {
            fprintf(stderr, "Ошибка построения сценария фрагментации\n");
            free(ids);
            memory_manager_destroy(&manager);
            return EXIT_FAILURE;
        }
        memory_reset_statistics(&manager);
        uint64_t result_id;
        const bool succeeded = memory_allocate(&manager, 2, &result_id);
        printf("%zu,%zu,%d\n", fragments, manager.inspected_segments, succeeded);
        free(ids);
        memory_manager_destroy(&manager);
    }
    return EXIT_SUCCESS;
}
