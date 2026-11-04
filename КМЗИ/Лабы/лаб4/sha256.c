#include "sha256.h"

#include <string.h>

#define SHA256_INITIAL_STATE_COUNT 8u
#define SHA256_K_COUNT 64u
#define SHA256_CHUNKS_PER_BLOCK 64u

static const uint32_t sha256_initial_state[SHA256_INITIAL_STATE_COUNT] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
};

static const uint32_t sha256_k[SHA256_K_COUNT] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u,
    0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
    0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
    0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
    0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
    0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
    0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
    0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
    0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
    0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
    0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u,
    0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
    0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u,
    0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
    0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
};

static uint32_t rotr32(uint32_t value, uint32_t bits)
{
    return (value >> bits) | (value << (32u - bits));
}

static uint32_t ch(uint32_t x, uint32_t y, uint32_t z)
{
    return (x & y) ^ (~x & z);
}

static uint32_t maj(uint32_t x, uint32_t y, uint32_t z)
{
    return (x & y) ^ (x & z) ^ (y & z);
}

static uint32_t sigma0(uint32_t x)
{
    return rotr32(x, 2u) ^ rotr32(x, 13u) ^ rotr32(x, 22u);
}

static uint32_t sigma1(uint32_t x)
{
    return rotr32(x, 6u) ^ rotr32(x, 11u) ^ rotr32(x, 25u);
}

static uint32_t gamma0(uint32_t x)
{
    return rotr32(x, 7u) ^ rotr32(x, 18u) ^ (x >> 3u);
}

static uint32_t gamma1(uint32_t x)
{
    return rotr32(x, 17u) ^ rotr32(x, 19u) ^ (x >> 10u);
}

static void sha256_transform(SHA256_CTX *ctx, const uint8_t data[SHA256_BLOCK_SIZE])
{
    uint32_t a, b, c, d, e, f, g, h;
    uint32_t w[64];
    size_t i;

    for (i = 0; i < 16u; ++i) {
        w[i] = ((uint32_t)data[i * 4u] << 24u) |
               ((uint32_t)data[i * 4u + 1u] << 16u) |
               ((uint32_t)data[i * 4u + 2u] << 8u) |
               ((uint32_t)data[i * 4u + 3u]);
    }
    for (i = 16u; i < 64u; ++i) {
        w[i] = gamma1(w[i - 2u]) + w[i - 7u] + gamma0(w[i - 15u]) + w[i - 16u];
    }

    a = ctx->state[0];
    b = ctx->state[1];
    c = ctx->state[2];
    d = ctx->state[3];
    e = ctx->state[4];
    f = ctx->state[5];
    g = ctx->state[6];
    h = ctx->state[7];

    for (i = 0; i < 64u; ++i) {
        uint32_t t1 = h + sigma1(e) + ch(e, f, g) + sha256_k[i] + w[i];
        uint32_t t2 = sigma0(a) + maj(a, b, c);
        h = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }

    ctx->state[0] += a;
    ctx->state[1] += b;
    ctx->state[2] += c;
    ctx->state[3] += d;
    ctx->state[4] += e;
    ctx->state[5] += f;
    ctx->state[6] += g;
    ctx->state[7] += h;
}

void sha256_init(SHA256_CTX *ctx)
{
    size_t i;
    if (ctx == NULL) {
        return;
    }
    for (i = 0; i < SHA256_INITIAL_STATE_COUNT; ++i) {
        ctx->state[i] = sha256_initial_state[i];
    }
    ctx->bitlen = 0u;
    ctx->buflen = 0u;
    memset(ctx->buffer, 0, sizeof(ctx->buffer));
}

void sha256_update(SHA256_CTX *ctx, const uint8_t *data, size_t len)
{
    size_t i;
    if (ctx == NULL || data == NULL) {
        return;
    }
    for (i = 0; i < len; ++i) {
        ctx->buffer[ctx->buflen++] = data[i];
        if (ctx->buflen == SHA256_BLOCK_SIZE) {
            sha256_transform(ctx, ctx->buffer);
            ctx->bitlen += 512u;
            ctx->buflen = 0u;
        }
    }
}

void sha256_final(SHA256_CTX *ctx, uint8_t out[SHA256_HASH_SIZE])
{
    size_t i;
    uint64_t bitlen;

    if (ctx == NULL || out == NULL) {
        return;
    }

    bitlen = ctx->bitlen + (uint64_t)ctx->buflen * 8u;
    ctx->buffer[ctx->buflen++] = 0x80u;
    if (ctx->buflen > 56u) {
        while (ctx->buflen < SHA256_BLOCK_SIZE) {
            ctx->buffer[ctx->buflen++] = 0u;
        }
        sha256_transform(ctx, ctx->buffer);
        ctx->buflen = 0u;
    }
    while (ctx->buflen < 56u) {
        ctx->buffer[ctx->buflen++] = 0u;
    }

    for (i = 0; i < 8u; ++i) {
        ctx->buffer[56u + i] = (uint8_t)((bitlen >> (56u - i * 8u)) & 0xffu);
    }
    sha256_transform(ctx, ctx->buffer);

    for (i = 0; i < 8u; ++i) {
        out[i * 4u] = (uint8_t)((ctx->state[i] >> 24u) & 0xffu);
        out[i * 4u + 1u] = (uint8_t)((ctx->state[i] >> 16u) & 0xffu);
        out[i * 4u + 2u] = (uint8_t)((ctx->state[i] >> 8u) & 0xffu);
        out[i * 4u + 3u] = (uint8_t)(ctx->state[i] & 0xffu);
    }
}

void sha256_compute(const uint8_t *data, size_t len, uint8_t out[SHA256_HASH_SIZE])
{
    SHA256_CTX ctx;
    sha256_init(&ctx);
    sha256_update(&ctx, data, len);
    sha256_final(&ctx, out);
}

int sha256_hmac(const uint8_t *key, size_t key_len, const uint8_t *data, size_t data_len, uint8_t out[SHA256_HASH_SIZE])
{
    uint8_t k_pad[SHA256_BLOCK_SIZE];
    uint8_t o_key_pad[SHA256_BLOCK_SIZE];
    uint8_t inner[SHA256_HASH_SIZE];
    SHA256_CTX ctx;
    size_t i;

    if (key == NULL || (data == NULL && data_len != 0u) || out == NULL) {
        return -1;
    }

    memset(k_pad, 0, sizeof(k_pad));
    if (key_len > SHA256_BLOCK_SIZE) {
        sha256_compute(key, key_len, k_pad);
        key_len = SHA256_HASH_SIZE;
    } else {
        memcpy(k_pad, key, key_len);
    }

    for (i = 0; i < SHA256_BLOCK_SIZE; ++i) {
        o_key_pad[i] = k_pad[i] ^ 0x5cu;
        k_pad[i] ^= 0x36u;
    }

    sha256_init(&ctx);
    sha256_update(&ctx, k_pad, sizeof(k_pad));
    if (data_len != 0u) {
        sha256_update(&ctx, data, data_len);
    }
    sha256_final(&ctx, inner);

    sha256_init(&ctx);
    sha256_update(&ctx, o_key_pad, sizeof(o_key_pad));
    sha256_update(&ctx, inner, sizeof(inner));
    sha256_final(&ctx, out);

    sha256_ctx_clear(&ctx);
    memset(k_pad, 0, sizeof(k_pad));
    memset(o_key_pad, 0, sizeof(o_key_pad));
    memset(inner, 0, sizeof(inner));
    return 0;
}

int sha256_hash_to_hex(const uint8_t hash[SHA256_HASH_SIZE], char *out_hex, size_t out_hex_len)
{
    static const char hex[] = "0123456789abcdef";
    size_t i;
    if (hash == NULL || out_hex == NULL || out_hex_len < SHA256_HASH_SIZE * 2u + 1u) {
        return -1;
    }
    for (i = 0; i < SHA256_HASH_SIZE; ++i) {
        out_hex[i * 2u] = hex[(hash[i] >> 4u) & 0x0fu];
        out_hex[i * 2u + 1u] = hex[hash[i] & 0x0fu];
    }
    out_hex[SHA256_HASH_SIZE * 2u] = '\0';
    return 0;
}

void sha256_ctx_clear(SHA256_CTX *ctx)
{
    if (ctx == NULL) {
        return;
    }
    memset(ctx, 0, sizeof(*ctx));
}

bool sha256_library_ready(void)
{
    return true;
}
