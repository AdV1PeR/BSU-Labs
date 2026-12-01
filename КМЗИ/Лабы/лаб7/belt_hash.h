#ifndef BELT_HASH_H
#define BELT_HASH_H

#include <stddef.h>
#include <stdint.h>

/* Хеширование belt-hash по СТБ 34.101.31.
   Реализация использует блочный шифр belt из лабораторной работы 3
   и функцию сжатия belt-compress. Выход — 32 байта (256 бит). */

#define BELT_HASH_SIZE 32

#ifdef __cplusplus
extern "C" {
#endif

void belt_hash(const uint8_t *data, size_t len, uint8_t out[BELT_HASH_SIZE]);

#ifdef __cplusplus
}
#endif

#endif /* BELT_HASH_H */
