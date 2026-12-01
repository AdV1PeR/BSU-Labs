#include "belt_hash.h"
#include "belt.h"

#include <string.h>

/* Начальное значение h — первые 32 байта таблицы H из СТБ 34.101.31. */
static const uint8_t BELT_H_INIT[32] = {
    0xB1, 0x94, 0xBA, 0xC8, 0x0A, 0x08, 0xF5, 0x3B,
    0x36, 0x6D, 0x00, 0x8E, 0x58, 0x4A, 0x5D, 0xE4,
    0x85, 0x04, 0xFA, 0x9D, 0x1B, 0xB6, 0xC7, 0xAC,
    0x25, 0x2E, 0x72, 0xC2, 0x02, 0xFD, 0xCE, 0x0D
};

static void xor16(uint8_t *dst, const uint8_t *a, const uint8_t *b)
{
    size_t i;
    for (i = 0u; i < 16u; ++i) {
        dst[i] = (uint8_t)(a[i] ^ b[i]);
    }
}

static void encrypt16(const uint8_t block[16], const uint8_t key[32],
                      uint8_t out[16])
{
    uint8_t tmp[16];
    belt_encrypt_block(block, key, tmp);
    memcpy(out, tmp, 16u);
}

/* Функция сжатия belt-compress: h <- compress(h, X).
   h и X — по 32 байта, h обновляется на месте. */
static void belt_compr(uint8_t h[32], const uint8_t X[32])
{
    uint8_t buf0[16];
    uint8_t buf1[16];
    uint8_t old_h0[16];
    uint8_t key[32];
    uint8_t t[16];

    /* buf0, buf1 <- h0 xor h1 */
    xor16(buf0, h, h + 16u);
    memcpy(buf1, buf0, 16u);

    /* buf0 <- beltBlock(buf0, X) xor buf1 */
    encrypt16(buf0, X, t);
    xor16(buf0, t, buf1);

    /* old_h0 <- h0; ключ K1 = buf0 || h1 */
    memcpy(old_h0, h, 16u);
    memcpy(key, buf0, 16u);
    memcpy(key + 16u, h + 16u, 16u);

    /* h0 <- beltBlock(X0, K1) xor X0 */
    encrypt16(X, key, t);
    xor16(h, t, X);

    /* buf1 <- ~buf0; ключ K2 = ~buf0 || old_h0 */
    {
        size_t i;
        for (i = 0u; i < 16u; ++i) {
            buf1[i] = (uint8_t)~buf0[i];
        }
    }
    memcpy(key, buf1, 16u);
    memcpy(key + 16u, old_h0, 16u);

    /* h1 <- beltBlock(X1, K2) xor X1 */
    encrypt16(X + 16u, key, t);
    xor16(h + 16u, t, X + 16u);
}

/* Вариант сжатия с накоплением s: s <- s xor buf0, h <- compress(h, X). */
static void belt_compr2(uint8_t s[16], uint8_t h[32], const uint8_t X[32])
{
    uint8_t buf0[16];
    uint8_t buf1[16];
    uint8_t old_h0[16];
    uint8_t key[32];
    uint8_t t[16];

    xor16(buf0, h, h + 16u);
    memcpy(buf1, buf0, 16u);
    encrypt16(buf0, X, t);
    xor16(buf0, t, buf1);
    xor16(s, s, buf0);

    memcpy(old_h0, h, 16u);
    memcpy(key, buf0, 16u);
    memcpy(key + 16u, h + 16u, 16u);
    encrypt16(X, key, t);
    xor16(h, t, X);

    {
        size_t i;
        for (i = 0u; i < 16u; ++i) {
            buf1[i] = (uint8_t)~buf0[i];
        }
    }
    memcpy(key, buf1, 16u);
    memcpy(key + 16u, old_h0, 16u);
    encrypt16(X + 16u, key, t);
    xor16(h + 16u, t, X + 16u);
}

/* Добавить 8*count битов к 128-битному счётчику (младшие слова первыми). */
static void add_bit_size(uint32_t ls[4], size_t count)
{
    uint64_t add = (uint64_t)count * 8u;
    uint64_t carry = 0u;
    size_t i;
    for (i = 0u; i < 4u; ++i) {
        uint64_t sum = (uint64_t)ls[i] + (add & 0xFFFFFFFFu) + carry;
        ls[i] = (uint32_t)sum;
        carry = sum >> 32u;
        add >>= 32u;
    }
}

void belt_hash(const uint8_t *data, size_t len, uint8_t out[BELT_HASH_SIZE])
{
    uint32_t ls[8];           /* [4] битовая длина || [4] переменная s */
    uint8_t h[32];
    uint8_t h1[32];
    uint8_t block[32];
    size_t filled = 0u;
    size_t rest = len;

    if (out == NULL || (data == NULL && len != 0u)) {
        return;
    }
    memset(ls, 0, sizeof(ls));
    memcpy(h, BELT_H_INIT, sizeof(h));
    add_bit_size(ls, len);

    /* Обработка полных 32-байтных блоков. */
    while (rest >= 32u) {
        belt_compr2((uint8_t *)(ls + 4), h, data);
        data += 32u;
        rest -= 32u;
    }
    if (rest != 0u) {
        memcpy(block, data, rest);
        filled = rest;
    }

    /* Финальное сжатие: сначала неполный блок, затем блок длины. */
    memcpy(h1, h, sizeof(h1));
    if (filled != 0u) {
        memset(block + filled, 0, 32u - filled);
        belt_compr2((uint8_t *)(ls + 4), h1, block);
    }
    belt_compr(h1, (const uint8_t *)ls);
    memcpy(out, h1, BELT_HASH_SIZE);
}
