#ifndef MEMORY_MANAGER_H
#define MEMORY_MANAGER_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint64_t id;
    size_t start;
    size_t size;
} memory_segment;

typedef struct {
    unsigned char *bytes;
    size_t capacity;
    memory_segment *segments;
    size_t segment_count;
    size_t segment_limit;
    uint64_t next_id;
    size_t inspected_segments;
} memory_manager;

bool memory_manager_init(memory_manager *manager, size_t capacity,
                         size_t maximum_segments);
void memory_manager_destroy(memory_manager *manager);
bool memory_allocate(memory_manager *manager, size_t size, uint64_t *segment_id);
bool memory_release(memory_manager *manager, uint64_t segment_id);
bool memory_write(memory_manager *manager, uint64_t segment_id, size_t offset,
                  const void *source, size_t length);
bool memory_read(memory_manager *manager, uint64_t segment_id, size_t offset,
                 void *destination, size_t length);
void memory_reset_statistics(memory_manager *manager);

#endif
