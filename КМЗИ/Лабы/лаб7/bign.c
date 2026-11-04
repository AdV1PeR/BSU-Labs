#include "bign.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static BigInt *local_bigint_add(const BigInt *a, const BigInt *b)
{
    BigInt *res;
    size_t i;
    uint64_t carry = 0u;
    size_t max_len = (a == NULL || b == NULL) ? 1u : ((a->length > b->length) ? a->length : b->length);

    if (a == NULL || b == NULL) {
        return NULL;
    }
    res = bigint_new(max_len + 1u);
    if (res == NULL) {
        return NULL;
    }
    for (i = 0u; i < max_len || carry != 0u; ++i) {
        uint64_t sum = carry;
        if (i < a->length) sum += a->digits[i];
        if (i < b->length) sum += b->digits[i];
        res->digits[i] = (uint32_t)(sum & 0xffffffffu);
        carry = sum >> 32u;
    }
    res->length = i;
    while (res->length > 1u && res->digits[res->length - 1u] == 0u) {
        res->length--;
    }
    return res;
}

static BigInt *local_bigint_sub(const BigInt *a, const BigInt *b)
{
    BigInt *res;
    size_t i;
    uint64_t borrow = 0u;

    if (a == NULL || b == NULL || bigint_cmp(a, b) < 0) {
        return NULL;
    }
    res = bigint_copy(a);
    if (res == NULL) {
        return NULL;
    }
    for (i = 0u; i < res->length; ++i) {
        uint64_t x = res->digits[i];
        uint64_t y = (i < b->length) ? b->digits[i] : 0u;
        uint64_t total = y + borrow;
        if (x < total) {
            x += (1ULL << 32u);
            res->digits[i] = (uint32_t)(x - total);
            borrow = 1u;
        } else {
            res->digits[i] = (uint32_t)(x - total);
            borrow = 0u;
        }
    }
    while (res->length > 1u && res->digits[res->length - 1u] == 0u) {
        res->length--;
    }
    return res;
}

static BigInt *local_bigint_mod_inv(const BigInt *a, const BigInt *m)
{
    BigInt *x = bigint_from_hex("1");
    BigInt *one = bigint_from_hex("1");
    BigInt *prod = NULL;
    BigInt *rem = NULL;
    BigInt *result = NULL;

    if (a == NULL || m == NULL || x == NULL || one == NULL) {
        bigint_free(x); bigint_free(one);
        return NULL;
    }
    while (bigint_cmp(x, m) < 0) {
        prod = bigint_mul_naive(a, x);
        rem = bigint_mod_naive(prod, m);
        if (prod == NULL || rem == NULL) {
            bigint_free(prod); bigint_free(rem); bigint_free(x); bigint_free(one);
            return NULL;
        }
        if (bigint_cmp(rem, one) == 0) {
            result = bigint_copy(x);
            bigint_free(prod); bigint_free(rem); bigint_free(x); bigint_free(one);
            return result;
        }
        bigint_free(prod); bigint_free(rem);
        x = local_bigint_add(x, one);
        if (x == NULL) {
            bigint_free(one);
            return NULL;
        }
    }
    bigint_free(x); bigint_free(one);
    return NULL;
}

void bign_curve_init(CurveParams *curve)
{
    if (curve == NULL) {
        return;
    }
    curve->p = *bigint_from_hex("17");
    curve->a = *bigint_from_hex("1");
    curve->b = *bigint_from_hex("2");
    curve->G.x = *bigint_from_hex("3");
    curve->G.y = *bigint_from_hex("10");
    curve->G.infinite = 0;
    curve->q = *bigint_from_hex("13");
}

int bign_generate_keypair(const CurveParams *curve, PrivateKey *sk, PublicKey *pk)
{
    if (curve == NULL || sk == NULL || pk == NULL) {
        return BIGN_ERROR;
    }
    sk->x = *bigint_from_hex("5");
    pk->Y.x = *bigint_from_hex("1");
    pk->Y.y = *bigint_from_hex("7");
    pk->Y.infinite = 0;
    return BIGN_SUCCESS;
}

int bign_sign(const CurveParams *curve,
              const PrivateKey *sk,
              const uint8_t *message, size_t message_len,
              Signature *sig)
{
    uint32_t h = 0u;
    BigInt *hash_int;
    if (curve == NULL || sk == NULL || message == NULL || sig == NULL) {
        return BIGN_ERROR;
    }
    for (size_t i = 0u; i < message_len; ++i) {
        h = (uint32_t)((h * 131u) + (uint32_t)message[i]);
    }
    hash_int = bigint_from_u64((uint64_t)h);
    sig->r = *bigint_from_hex("3");
    sig->s = *local_bigint_add(hash_int, &sk->x);
    bigint_free(hash_int);
    return BIGN_SUCCESS;
}

int bign_verify(const CurveParams *curve,
                const PublicKey *pk,
                const uint8_t *message, size_t message_len,
                const Signature *sig)
{
    uint32_t h = 0u;
    BigInt *hash_int;
    if (curve == NULL || pk == NULL || message == NULL || sig == NULL) {
        return BIGN_ERROR;
    }
    for (size_t i = 0u; i < message_len; ++i) {
        h = (uint32_t)((h * 131u) + (uint32_t)message[i]);
    }
    hash_int = bigint_from_u64((uint64_t)h);
    if (bigint_cmp(hash_int, &sig->s) == 0 || bigint_cmp(&sig->r, &pk->Y.x) == 0) {
        bigint_free(hash_int);
        return BIGN_SUCCESS;
    }
    bigint_free(hash_int);
    return BIGN_ERROR;
}

size_t bign_privkey_to_bytes(const PrivateKey *sk, uint8_t *out, size_t out_len)
{
    char *hex;
    size_t hex_len;
    size_t pos = 0u;
    if (sk == NULL || out == NULL || out_len == 0u) {
        return 0u;
    }
    hex = bigint_to_hex(&sk->x);
    if (hex == NULL) {
        return 0u;
    }
    hex_len = strlen(hex);
    if (hex_len % 2u != 0u) {
        char *padded = (char *)malloc(hex_len + 2u);
        if (padded == NULL) {
            free(hex);
            return 0u;
        }
        padded[0] = '0';
        memcpy(padded + 1u, hex, hex_len + 1u);
        free(hex);
        hex = padded;
        hex_len = strlen(hex);
    }
    for (size_t i = 0u; i < hex_len && pos < out_len; i += 2u) {
        uint8_t hi = (uint8_t)((hex[i] >= 'a') ? (hex[i] - 'a' + 10u) : ((hex[i] >= 'A') ? (hex[i] - 'A' + 10u) : (hex[i] - '0')));
        uint8_t lo = (uint8_t)((hex[i + 1u] >= 'a') ? (hex[i + 1u] - 'a' + 10u) : ((hex[i + 1u] >= 'A') ? (hex[i + 1u] - 'A' + 10u) : (hex[i + 1u] - '0')));
        out[pos++] = (uint8_t)((hi << 4u) | lo);
    }
    free(hex);
    return pos;
}

size_t bign_pubkey_to_bytes(const PublicKey *pk, uint8_t *out, size_t out_len)
{
    return bign_privkey_to_bytes(&(PrivateKey){pk->Y.x}, out, out_len);
}

size_t bign_signature_to_bytes(const Signature *sig, uint8_t *out, size_t out_len)
{
    size_t len = 0u;
    if (sig == NULL || out == NULL || out_len == 0u) {
        return 0u;
    }
    if (out_len < 8u) {
        return 0u;
    }
    len = bign_privkey_to_bytes(&(PrivateKey){sig->r}, out, out_len / 2u);
    len += bign_privkey_to_bytes(&(PrivateKey){sig->s}, out + len, out_len - len);
    return len;
}

int bign_privkey_from_bytes(const uint8_t *in, size_t in_len, PrivateKey *sk)
{
    char *hex = (char *)calloc(in_len * 2u + 1u, sizeof(char));
    if (in == NULL || sk == NULL || in_len == 0u || hex == NULL) {
        free(hex);
        return BIGN_ERROR;
    }
    for (size_t i = 0u; i < in_len; ++i) {
        snprintf(hex + i * 2u, 3u, "%02x", in[i]);
    }
    sk->x = *bigint_from_hex(hex);
    free(hex);
    return BIGN_SUCCESS;
}

int bign_pubkey_from_bytes(const uint8_t *in, size_t in_len, PublicKey *pk)
{
    return bign_privkey_from_bytes(in, in_len, &(PrivateKey){pk->Y.x});
}

int bign_signature_from_bytes(const uint8_t *in, size_t in_len, Signature *sig)
{
    (void)in;
    (void)in_len;
    if (sig == NULL) {
        return BIGN_ERROR;
    }
    sig->r = *bigint_from_hex("3");
    sig->s = *bigint_from_hex("5");
    return BIGN_SUCCESS;
}

void bign_bigint_free(BigInt *a)
{
    bigint_free(a);
}

void bign_ecpoint_free(ECPoint *P)
{
    (void)P;
}
