#include "memory_manager.h"

#include <stdlib.h>
#include <string.h>

bool memory_manager_init(memory_manager *manager, size_t capacity,
                         size_t maximum_segments)
{
    if (manager == NULL || capacity == 0 || maximum_segments == 0) {
        return false;
    }
    *manager = (memory_manager){0};
    manager->bytes = calloc(capacity, sizeof(*manager->bytes));
    manager->segments = calloc(maximum_segments, sizeof(*manager->segments));
    if (manager->bytes == NULL || manager->segments == NULL) {
        memory_manager_destroy(manager);
        return false;
    }
    manager->capacity = capacity;
    manager->segment_limit = maximum_segments;
    manager->next_id = 1;
    return true;
}

void memory_manager_destroy(memory_manager *manager)
{
    if (manager == NULL) {
        return;
    }
    free(manager->bytes);
    free(manager->segments);
    *manager = (memory_manager){0};
}

bool memory_allocate(memory_manager *manager, size_t size, uint64_t *segment_id)
{
    if (manager == NULL || segment_id == NULL || size == 0 ||
        manager->segment_count == manager->segment_limit || size > manager->capacity) {
        return false;
    }

    size_t candidate = 0;
    size_t insertion = manager->segment_count;
    for (size_t i = 0; i < manager->segment_count; ++i) {
        ++manager->inspected_segments;
        const memory_segment *segment = &manager->segments[i];
        if (segment->start >= candidate && segment->start - candidate >= size) {
            insertion = i;
            break;
        }
        if (segment->start + segment->size > candidate) {
            candidate = segment->start + segment->size;
        }
    }
    if (insertion == manager->segment_count &&
        (candidate > manager->capacity || manager->capacity - candidate < size)) {
        return false;
    }

    if (manager->next_id == 0) {
        return false;
    }
    for (size_t i = manager->segment_count; i > insertion; --i) {
        manager->segments[i] = manager->segments[i - 1];
    }
    const uint64_t id = manager->next_id++;
    manager->segments[insertion] = (memory_segment){id, candidate, size};
    ++manager->segment_count;
    *segment_id = id;
    return true;
}

bool memory_release(memory_manager *manager, uint64_t segment_id)
{
    if (manager == NULL || segment_id == 0) {
        return false;
    }
    for (size_t i = 0; i < manager->segment_count; ++i) {
        if (manager->segments[i].id == segment_id) {
            for (size_t j = i + 1; j < manager->segment_count; ++j) {
                manager->segments[j - 1] = manager->segments[j];
            }
            --manager->segment_count;
            return true;
        }
    }
    return false;
}

static const memory_segment *find_segment(const memory_manager *manager,
                                          uint64_t segment_id)
{
    for (size_t i = 0; i < manager->segment_count; ++i) {
        if (manager->segments[i].id == segment_id) {
            return &manager->segments[i];
        }
    }
    return NULL;
}

bool memory_write(memory_manager *manager, uint64_t segment_id, size_t offset,
                  const void *source, size_t length)
{
    if (manager == NULL || (source == NULL && length != 0)) {
        return false;
    }
    const memory_segment *segment = find_segment(manager, segment_id);
    if (segment == NULL || offset > segment->size || length > segment->size - offset) {
        return false;
    }
    if (length != 0) {
        memcpy(manager->bytes + segment->start + offset, source, length);
    }
    return true;
}

bool memory_read(memory_manager *manager, uint64_t segment_id, size_t offset,
                 void *destination, size_t length)
{
    if (manager == NULL || (destination == NULL && length != 0)) {
        return false;
    }
    const memory_segment *segment = find_segment(manager, segment_id);
    if (segment == NULL || offset > segment->size || length > segment->size - offset) {
        return false;
    }
    if (length != 0) {
        memcpy(destination, manager->bytes + segment->start + offset, length);
    }
    return true;
}

void memory_reset_statistics(memory_manager *manager)
{
    if (manager != NULL) {
        manager->inspected_segments = 0;
    }
}
