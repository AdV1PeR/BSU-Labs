/*
 * Реализация блочного шифра belt-block и режимов ECB/CBC,
 * а также имитовставки belt-mac по СТБ 34.101.31.
 *
 * Обозначения стандарта:
 *   X = x1 x2 x3 x4  — 128-битный блок (четыре 32-битных слова);
 *   K = k1 ... k8    — 256-битный ключ (восемь 32-битных слов);
 *   H                — 256-байтный H-блок (таблица подстановок);
 *   G_r              — узел замены: побайтная подстановка H и циклический
 *                      сдвиг слова влево на r бит.
 * Все слова читаются и записываются в порядке little-endian.
 */

#include "belt.h"

#include <stdlib.h>
#include <string.h>

/* H-блок стандарта СТБ 34.101.31 (приложение А). */
static const uint8_t belt_h[256] = {
    0xB1, 0x94, 0xBA, 0xC8, 0x0A, 0x08, 0xF5, 0x3B,
    0x36, 0x6D, 0x00, 0x8E, 0x58, 0x4A, 0x5D, 0xE4,
    0x85, 0x04, 0xFA, 0x9D, 0x1B, 0xB6, 0xC7, 0xAC,
    0x25, 0x2E, 0x72, 0xC2, 0x02, 0xFD, 0xCE, 0x0D,
    0x5B, 0xE3, 0xD6, 0x12, 0x17, 0xB9, 0x61, 0x81,
    0xFE, 0x67, 0x86, 0xAD, 0x71, 0x6B, 0x89, 0x0B,
    0x5C, 0xB0, 0xC0, 0xFF, 0x33, 0xC3, 0x56, 0xB8,
    0x35, 0xC4, 0x05, 0xAE, 0xD8, 0xE0, 0x7F, 0x99,
    0xE1, 0x2B, 0xDC, 0x1A, 0xE2, 0x82, 0x57, 0xEC,
    0x70, 0x3F, 0xCC, 0xF0, 0x95, 0xEE, 0x8D, 0xF1,
    0xC1, 0xAB, 0x76, 0x38, 0x9F, 0xE6, 0x78, 0xCA,
    0xF7, 0xC6, 0xF8, 0x60, 0xD5, 0xBB, 0x9C, 0x4F,
    0xF3, 0x3C, 0x65, 0x7B, 0x63, 0x7C, 0x30, 0x6A,
    0xDD, 0x4E, 0xA7, 0x79, 0x9E, 0xB2, 0x3D, 0x31,
    0x3E, 0x98, 0xB5, 0x6E, 0x27, 0xD3, 0xBC, 0xCF,
    0x59, 0x1E, 0x18, 0x1F, 0x4C, 0x5A, 0xB7, 0x93,
    0xE9, 0xDE, 0xE7, 0x2C, 0x8F, 0x0C, 0x0F, 0xA6,
    0x2D, 0xDB, 0x49, 0xF4, 0x6F, 0x73, 0x96, 0x47,
    0x06, 0x07, 0x53, 0x16, 0xED, 0x24, 0x7A, 0x37,
    0x39, 0xCB, 0xA3, 0x83, 0x03, 0xA9, 0x8B, 0xF6,
    0x92, 0xBD, 0x9B, 0x1C, 0xE5, 0xD1, 0x41, 0x01,
    0x54, 0x45, 0xFB, 0xC9, 0x5E, 0x4D, 0x0E, 0xF2,
    0x68, 0x20, 0x80, 0xAA, 0x22, 0x7D, 0x64, 0x2F,
    0x26, 0x87, 0xF9, 0x34, 0x90, 0x40, 0x55, 0x11,
    0xBE, 0x32, 0x97, 0x13, 0x43, 0xFC, 0x9A, 0x48,
    0xA0, 0x2A, 0x88, 0x5F, 0x19, 0x4B, 0x09, 0xA1,
    0x7E, 0xCD, 0xA4, 0xD0, 0x15, 0x44, 0xAF, 0x8C,
    0xA5, 0x84, 0x50, 0xBF, 0x66, 0xD2, 0xE8, 0x8A,
    0xA2, 0xD7, 0x46, 0x52, 0x42, 0xA8, 0xDF, 0xB3,
    0x69, 0x74, 0xC5, 0x51, 0xEB, 0x23, 0x29, 0x21,
    0xD4, 0xEF, 0xD9, 0xB4, 0x3A, 0x62, 0x28, 0x75,
    0x91, 0x14, 0x10, 0xEA, 0x77, 0x6C, 0xDA, 0x1D
};

static uint32_t rotl32(uint32_t value, unsigned shift)
{
    return (value << shift) | (value >> (32u - shift));
}

static uint32_t load_le32(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static void store_le32(uint8_t *p, uint32_t value)
{
    p[0] = (uint8_t)(value & 0xFF);
    p[1] = (uint8_t)((value >> 8) & 0xFF);
    p[2] = (uint8_t)((value >> 16) & 0xFF);
    p[3] = (uint8_t)((value >> 24) & 0xFF);
}

/* Узел замены G_r: побайтная подстановка H, затем циклический сдвиг. */
static uint32_t belt_g(uint32_t x, unsigned shift)
{
    uint32_t y = (uint32_t)belt_h[x & 0xFFu] |
                 ((uint32_t)belt_h[(x >> 8) & 0xFFu] << 8) |
                 ((uint32_t)belt_h[(x >> 16) & 0xFFu] << 16) |
                 ((uint32_t)belt_h[(x >> 24) & 0xFFu] << 24);
    return rotl32(y, shift);
}

/* Номер тактового ключа: прямой порядок при зашифровании,
   обратный — при расшифровании (шаг 2 алгоритма стандарта). */
static uint32_t belt_subkey(const uint32_t key[8], unsigned round, unsigned step,
                            int decrypt)
{
    unsigned index;
    if (!decrypt) {
        index = (7u * round - 7u + step) % 8u;
    } else {
        index = (7u * round - 1u - step) % 8u;
    }
    return key[index];
}

/* Один такт (шаги 2.1–2.9) над регистрами a, b, c, d. */
static void belt_round(uint32_t *a, uint32_t *b, uint32_t *c, uint32_t *d,
                       const uint32_t key[8], unsigned round, int decrypt)
{
    *b ^= belt_g(*a + belt_subkey(key, round, 0, decrypt), 5);
    *c ^= belt_g(*d + belt_subkey(key, round, 1, decrypt), 21);
    *a -= belt_g(*b + belt_subkey(key, round, 2, decrypt), 13);
    *c += *b;
    *b += belt_g(*c + belt_subkey(key, round, 3, decrypt), 21) ^ round;
    *c -= *b;
    *d += belt_g(*c + belt_subkey(key, round, 4, decrypt), 13);
    *b ^= belt_g(*a + belt_subkey(key, round, 5, decrypt), 21);
    *c ^= belt_g(*d + belt_subkey(key, round, 6, decrypt), 5);
}

static void swap_words(uint32_t *left, uint32_t *right)
{
    uint32_t tmp = *left;
    *left = *right;
    *right = tmp;
}

static void belt_block_words(uint32_t w[4], const uint32_t key[8], int decrypt)
{
    uint32_t a = w[0];
    uint32_t b = w[1];
    uint32_t c = w[2];
    uint32_t d = w[3];

    if (!decrypt) {
        belt_round(&a, &b, &c, &d, key, 1u, 0);
        belt_round(&b, &d, &a, &c, key, 2u, 0);
        belt_round(&d, &c, &b, &a, key, 3u, 0);
        belt_round(&c, &a, &d, &b, key, 4u, 0);
        belt_round(&a, &b, &c, &d, key, 5u, 0);
        belt_round(&b, &d, &a, &c, key, 6u, 0);
        belt_round(&d, &c, &b, &a, key, 7u, 0);
        belt_round(&c, &a, &d, &b, key, 8u, 0);
        swap_words(&a, &b);
        swap_words(&c, &d);
        swap_words(&b, &c);
    } else {
        belt_round(&a, &b, &c, &d, key, 8u, 1);
        belt_round(&c, &a, &d, &b, key, 7u, 1);
        belt_round(&d, &c, &b, &a, key, 6u, 1);
        belt_round(&b, &d, &a, &c, key, 5u, 1);
        belt_round(&a, &b, &c, &d, key, 4u, 1);
        belt_round(&c, &a, &d, &b, key, 3u, 1);
        belt_round(&d, &c, &b, &a, key, 2u, 1);
        belt_round(&b, &d, &a, &c, key, 1u, 1);
        swap_words(&a, &b);
        swap_words(&c, &d);
        swap_words(&a, &d);
    }

    w[0] = a;
    w[1] = b;
    w[2] = c;
    w[3] = d;
}

static void belt_key_words(uint32_t key_words[8], const uint8_t key[BELT_KEY_SIZE])
{
    size_t i;
    for (i = 0u; i < 8u; ++i) {
        key_words[i] = load_le32(key + 4u * i);
    }
}

void belt_encrypt_block(const uint8_t in[BELT_BLOCK_SIZE],
                        const uint8_t key[BELT_KEY_SIZE],
                        uint8_t out[BELT_BLOCK_SIZE])
{
    uint32_t key_words[8];
    uint32_t block[4];
    size_t i;

    if (in == NULL || key == NULL || out == NULL) {
        return;
    }
    belt_key_words(key_words, key);
    for (i = 0u; i < 4u; ++i) {
        block[i] = load_le32(in + 4u * i);
    }
    belt_block_words(block, key_words, 0);
    for (i = 0u; i < 4u; ++i) {
        store_le32(out + 4u * i, block[i]);
    }
}

void belt_decrypt_block(const uint8_t in[BELT_BLOCK_SIZE],
                        const uint8_t key[BELT_KEY_SIZE],
                        uint8_t out[BELT_BLOCK_SIZE])
{
    uint32_t key_words[8];
    uint32_t block[4];
    size_t i;

    if (in == NULL || key == NULL || out == NULL) {
        return;
    }
    belt_key_words(key_words, key);
    for (i = 0u; i < 4u; ++i) {
        block[i] = load_le32(in + 4u * i);
    }
    belt_block_words(block, key_words, 1);
    for (i = 0u; i < 4u; ++i) {
        store_le32(out + 4u * i, block[i]);
    }
}

static void xor_block(uint8_t *dst, const uint8_t *src)
{
    size_t i;
    if (dst == NULL || src == NULL) {
        return;
    }
    for (i = 0u; i < BELT_BLOCK_SIZE; ++i) {
        dst[i] ^= src[i];
    }
}

static int pkcs7_pad(const uint8_t *in, size_t in_len, uint8_t *out, size_t *out_len)
{
    size_t padded_len;
    uint8_t pad_value;
    size_t i;

    if (in == NULL || out == NULL || out_len == NULL) {
        return -1;
    }
    if (in_len > SIZE_MAX - BELT_BLOCK_SIZE) {
        return -1;
    }
    pad_value = (uint8_t)(BELT_BLOCK_SIZE - (in_len % BELT_BLOCK_SIZE));
    if (pad_value == 0u) {
        pad_value = BELT_BLOCK_SIZE;
    }
    padded_len = in_len + (size_t)pad_value;
    if (padded_len < in_len) {
        return -1;
    }
    memcpy(out, in, in_len);
    for (i = in_len; i < padded_len; ++i) {
        out[i] = pad_value;
    }
    *out_len = padded_len;
    return 0;
}

static int pkcs7_unpad(const uint8_t *in, size_t in_len, uint8_t *out, size_t *out_len)
{
    uint8_t pad_value;
    size_t i;

    if (in == NULL || out == NULL || out_len == NULL || in_len == 0u) {
        return -1;
    }
    pad_value = in[in_len - 1u];
    if (pad_value == 0u || pad_value > BELT_BLOCK_SIZE) {
        return -2;
    }
    if (in_len < (size_t)pad_value) {
        return -2;
    }
    for (i = in_len - (size_t)pad_value; i < in_len; ++i) {
        if (in[i] != pad_value) {
            return -2;
        }
    }
    memcpy(out, in, in_len - (size_t)pad_value);
    *out_len = in_len - (size_t)pad_value;
    return 0;
}

int belt_encrypt_ecb(const uint8_t *in, size_t in_len,
                     const uint8_t key[BELT_KEY_SIZE],
                     uint8_t *out, size_t *out_len)
{
    uint8_t *padded = NULL;
    size_t padded_len = 0u;
    size_t offset;

    if (in == NULL || key == NULL || out == NULL || out_len == NULL) {
        return -1;
    }
    if (in_len > SIZE_MAX - BELT_BLOCK_SIZE) {
        return -1;
    }
    padded = (uint8_t *)malloc(in_len + BELT_BLOCK_SIZE);
    if (padded == NULL) {
        return -1;
    }
    if (pkcs7_pad(in, in_len, padded, &padded_len) != 0) {
        free(padded);
        return -1;
    }
    for (offset = 0u; offset < padded_len; offset += BELT_BLOCK_SIZE) {
        belt_encrypt_block(padded + offset, key, out + offset);
    }
    *out_len = padded_len;
    free(padded);
    return 0;
}

int belt_decrypt_ecb(const uint8_t *in, size_t in_len,
                     const uint8_t key[BELT_KEY_SIZE],
                     uint8_t *out, size_t *out_len)
{
    uint8_t *tmp = NULL;
    size_t offset;
    int status;

    if (in == NULL || key == NULL || out == NULL || out_len == NULL ||
        in_len == 0u || (in_len % BELT_BLOCK_SIZE) != 0u) {
        return -1;
    }
    tmp = (uint8_t *)malloc(in_len);
    if (tmp == NULL) {
        return -1;
    }
    for (offset = 0u; offset < in_len; offset += BELT_BLOCK_SIZE) {
        belt_decrypt_block(in + offset, key, tmp + offset);
    }
    status = pkcs7_unpad(tmp, in_len, out, out_len);
    free(tmp);
    return status;
}

int belt_encrypt_cbc(const uint8_t *in, size_t in_len,
                     const uint8_t key[BELT_KEY_SIZE],
                     const uint8_t iv[BELT_BLOCK_SIZE],
                     uint8_t *out, size_t *out_len)
{
    uint8_t *padded = NULL;
    size_t padded_len = 0u;
    uint8_t current_iv[BELT_BLOCK_SIZE];
    size_t offset;

    if (in == NULL || key == NULL || iv == NULL || out == NULL || out_len == NULL) {
        return -1;
    }
    if (in_len > SIZE_MAX - BELT_BLOCK_SIZE) {
        return -1;
    }
    padded = (uint8_t *)malloc(in_len + BELT_BLOCK_SIZE);
    if (padded == NULL) {
        return -1;
    }
    if (pkcs7_pad(in, in_len, padded, &padded_len) != 0) {
        free(padded);
        return -1;
    }
    memcpy(current_iv, iv, BELT_BLOCK_SIZE);
    for (offset = 0u; offset < padded_len; offset += BELT_BLOCK_SIZE) {
        uint8_t block[BELT_BLOCK_SIZE];
        uint8_t enc_block[BELT_BLOCK_SIZE];
        memcpy(block, padded + offset, BELT_BLOCK_SIZE);
        xor_block(block, current_iv);
        belt_encrypt_block(block, key, enc_block);
        memcpy(out + offset, enc_block, BELT_BLOCK_SIZE);
        memcpy(current_iv, enc_block, BELT_BLOCK_SIZE);
    }
    *out_len = padded_len;
    free(padded);
    return 0;
}

int belt_decrypt_cbc(const uint8_t *in, size_t in_len,
                     const uint8_t key[BELT_KEY_SIZE],
                     const uint8_t iv[BELT_BLOCK_SIZE],
                     uint8_t *out, size_t *out_len)
{
    uint8_t previous[BELT_BLOCK_SIZE];
    size_t offset;
    uint8_t *tmp = NULL;
    int status;

    if (in == NULL || key == NULL || iv == NULL || out == NULL ||
        out_len == NULL || in_len == 0u ||
        (in_len % BELT_BLOCK_SIZE) != 0u) {
        return -1;
    }
    tmp = (uint8_t *)malloc(in_len);
    if (tmp == NULL) {
        return -1;
    }
    memcpy(previous, iv, BELT_BLOCK_SIZE);
    for (offset = 0u; offset < in_len; offset += BELT_BLOCK_SIZE) {
        uint8_t block[BELT_BLOCK_SIZE];
        uint8_t dec_block[BELT_BLOCK_SIZE];
        memcpy(block, in + offset, BELT_BLOCK_SIZE);
        belt_decrypt_block(block, key, dec_block);
        xor_block(dec_block, previous);
        memcpy(tmp + offset, dec_block, BELT_BLOCK_SIZE);
        memcpy(previous, block, BELT_BLOCK_SIZE);
    }
    status = pkcs7_unpad(tmp, in_len, out, out_len);
    free(tmp);
    return status;
}

uint8_t *belt_encrypt_ecb_alloc(const uint8_t *in, size_t in_len,
                                const uint8_t key[BELT_KEY_SIZE],
                                size_t *out_len)
{
    uint8_t *out;
    size_t padded_len;

    if (in == NULL || key == NULL || out_len == NULL) {
        return NULL;
    }
    if (in_len > SIZE_MAX - BELT_BLOCK_SIZE) {
        return NULL;
    }
    padded_len = in_len + BELT_BLOCK_SIZE;
    out = (uint8_t *)malloc(padded_len);
    if (out == NULL) {
        return NULL;
    }
    if (belt_encrypt_ecb(in, in_len, key, out, &padded_len) != 0) {
        free(out);
        return NULL;
    }
    *out_len = padded_len;
    return out;
}

uint8_t *belt_encrypt_cbc_alloc(const uint8_t *in, size_t in_len,
                                const uint8_t key[BELT_KEY_SIZE],
                                const uint8_t iv[BELT_BLOCK_SIZE],
                                size_t *out_len)
{
    uint8_t *out;
    size_t padded_len;

    if (in == NULL || key == NULL || iv == NULL || out_len == NULL) {
        return NULL;
    }
    if (in_len > SIZE_MAX - BELT_BLOCK_SIZE) {
        return NULL;
    }
    padded_len = in_len + BELT_BLOCK_SIZE;
    out = (uint8_t *)malloc(padded_len);
    if (out == NULL) {
        return NULL;
    }
    if (belt_encrypt_cbc(in, in_len, key, iv, out, &padded_len) != 0) {
        free(out);
        return NULL;
    }
    *out_len = padded_len;
    return out;
}

/*
 * Имитовставка belt-mac (СТБ 34.101.31, раздел 7).
 * s — накопленное состояние, r = belt-block(0) на том же ключе.
 * Последний блок обрабатывается отдельно и дополняется: полный — как есть,
 * неполный — байтом 0x80 и нулями, после чего к s добавляются слова r
 * по правилам стандарта и выполняется финальное зашифрование.
 */
int belt_mac(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE],
             uint8_t out_mac[BELT_MAC_SIZE])
{
    uint32_t key_words[8];
    uint32_t s[4] = {0u, 0u, 0u, 0u};
    uint32_t r[4] = {0u, 0u, 0u, 0u};
    uint32_t block[4];
    uint32_t mac[4];
    size_t complete_blocks;
    size_t remainder;
    size_t accumulate;
    size_t i;
    int full_final;

    if (in == NULL || key == NULL || out_mac == NULL) {
        return -1;
    }
    belt_key_words(key_words, key);
    belt_block_words(r, key_words, 0);

    complete_blocks = in_len / BELT_BLOCK_SIZE;
    remainder = in_len % BELT_BLOCK_SIZE;
    full_final = (remainder == 0u && complete_blocks > 0u);
    accumulate = full_final ? complete_blocks - 1u : complete_blocks;

    for (i = 0u; i < accumulate; ++i) {
        size_t j;
        const uint8_t *current = in + i * BELT_BLOCK_SIZE;
        for (j = 0u; j < 4u; ++j) {
            s[j] ^= load_le32(current + 4u * j);
        }
        belt_block_words(s, key_words, 0);
    }

    if (full_final) {
        const uint8_t *last = in + (complete_blocks - 1u) * BELT_BLOCK_SIZE;
        size_t j;
        for (j = 0u; j < 4u; ++j) {
            block[j] = load_le32(last + 4u * j);
        }
        mac[0] = s[0] ^ block[0] ^ r[1];
        mac[1] = s[1] ^ block[1] ^ r[2];
        mac[2] = s[2] ^ block[2] ^ r[3];
        mac[3] = s[3] ^ block[3] ^ r[0] ^ r[1];
    } else {
        uint8_t tail[BELT_BLOCK_SIZE];
        size_t j;
        memset(tail, 0, sizeof(tail));
        if (remainder > 0u) {
            memcpy(tail, in + complete_blocks * BELT_BLOCK_SIZE, remainder);
        }
        tail[remainder] = 0x80;
        for (j = 0u; j < 4u; ++j) {
            block[j] = load_le32(tail + 4u * j);
        }
        mac[0] = s[0] ^ block[0] ^ r[0] ^ r[3];
        mac[1] = s[1] ^ block[1] ^ r[0];
        mac[2] = s[2] ^ block[2] ^ r[1];
        mac[3] = s[3] ^ block[3] ^ r[2];
    }

    belt_block_words(mac, key_words, 0);
    store_le32(out_mac, mac[0]);
    store_le32(out_mac + 4, mac[1]);
    return 0;
}

bool belt_library_ready(void)
{
    return true;
}
