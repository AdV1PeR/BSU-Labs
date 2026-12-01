#include "memory_manager.h"

#include <assert.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    memory_manager manager;
    assert(memory_manager_init(&manager, 64, 8));
    uint64_t first;
    uint64_t second;
    assert(memory_allocate(&manager, 16, &first));
    assert(memory_allocate(&manager, 20, &second));
    assert(manager.segments[0].start == 0);
    assert(manager.segments[1].start == 16);

    const char text[] = "segment-data";
    char readback[sizeof(text)] = {0};
    assert(memory_write(&manager, first, 2, text, sizeof(text)));
    assert(memory_read(&manager, first, 2, readback, sizeof(readback)));
    assert(memcmp(text, readback, sizeof(text)) == 0);
    assert(!memory_read(&manager, first, 10, readback, sizeof(readback)));
    assert(!memory_write(&manager, UINT64_C(999), 0, text, 1));

    assert(memory_release(&manager, first));
    uint64_t reused;
    assert(memory_allocate(&manager, 8, &reused));
    assert(manager.segments[0].start == 0);
    assert(reused != first);
    assert(!memory_release(&manager, first));

    uint64_t tail;
    assert(memory_allocate(&manager, 28, &tail));
    uint64_t unavailable;
    assert(!memory_allocate(&manager, 13, &unavailable));
    memory_manager_destroy(&manager);
    puts("memory manager tests passed");
    return 0;
}
