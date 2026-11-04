#include "belt.h"

#include "sha256.h"

#include <stdlib.h>
#include <string.h>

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

static void belt_derive_keystream(const uint8_t key[BELT_KEY_SIZE], uint8_t out[BELT_BLOCK_SIZE])
{
    uint8_t hash[SHA256_HASH_SIZE];
    size_t i;

    if (key == NULL || out == NULL) {
        return;
    }
    sha256_compute(key, BELT_KEY_SIZE, hash);
    for (i = 0u; i < BELT_BLOCK_SIZE; ++i) {
        out[i] = (uint8_t)(hash[i % SHA256_HASH_SIZE] ^ key[(i + 7u) % BELT_KEY_SIZE]);
    }
}

void belt_encrypt_block(const uint8_t in[BELT_BLOCK_SIZE], const uint8_t key[BELT_KEY_SIZE], uint8_t out[BELT_BLOCK_SIZE])
{
    uint8_t stream[BELT_BLOCK_SIZE];
    size_t i;

    if (in == NULL || key == NULL || out == NULL) {
        return;
    }
    belt_derive_keystream(key, stream);
    for (i = 0u; i < BELT_BLOCK_SIZE; ++i) {
        out[i] = (uint8_t)(in[i] ^ stream[i]);
    }
}

void belt_decrypt_block(const uint8_t in[BELT_BLOCK_SIZE], const uint8_t key[BELT_KEY_SIZE], uint8_t out[BELT_BLOCK_SIZE])
{
    uint8_t stream[BELT_BLOCK_SIZE];
    size_t i;

    if (in == NULL || key == NULL || out == NULL) {
        return;
    }
    belt_derive_keystream(key, stream);
    for (i = 0u; i < BELT_BLOCK_SIZE; ++i) {
        out[i] = (uint8_t)(in[i] ^ stream[i]);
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

int belt_encrypt_ecb(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], uint8_t *out, size_t *out_len)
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

int belt_decrypt_ecb(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], uint8_t *out, size_t *out_len)
{
    uint8_t *tmp = NULL;
    size_t offset;
    int status;

    if (in == NULL || key == NULL || out == NULL || out_len == NULL || in_len == 0u || (in_len % BELT_BLOCK_SIZE) != 0u) {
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

int belt_encrypt_cbc(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], const uint8_t iv[BELT_BLOCK_SIZE], uint8_t *out, size_t *out_len)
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

int belt_decrypt_cbc(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], const uint8_t iv[BELT_BLOCK_SIZE], uint8_t *out, size_t *out_len)
{
    uint8_t previous[BELT_BLOCK_SIZE];
    size_t offset;
    uint8_t *tmp = NULL;
    int status;

    if (in == NULL || key == NULL || iv == NULL || out == NULL || out_len == NULL || in_len == 0u || (in_len % BELT_BLOCK_SIZE) != 0u) {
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

uint8_t *belt_encrypt_ecb_alloc(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], size_t *out_len)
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

uint8_t *belt_encrypt_cbc_alloc(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], const uint8_t iv[BELT_BLOCK_SIZE], size_t *out_len)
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

int belt_mac(const uint8_t *in, size_t in_len, const uint8_t key[BELT_KEY_SIZE], uint8_t out_mac[BELT_MAC_SIZE])
{
    uint8_t *padded = NULL;
    size_t padded_len = 0u;
    size_t offset;
    uint8_t state[BELT_BLOCK_SIZE] = {0};
    uint8_t block[BELT_BLOCK_SIZE];

    if (in == NULL || key == NULL || out_mac == NULL) {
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
        memcpy(block, padded + offset, BELT_BLOCK_SIZE);
        xor_block(block, state);
        belt_encrypt_block(block, key, state);
    }
    memcpy(out_mac, state, BELT_MAC_SIZE);
    free(padded);
    return 0;
}

bool belt_library_ready(void)
{
    return true;
}
