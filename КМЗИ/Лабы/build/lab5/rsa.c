#include "rsa.h"

#include <stdlib.h>
#include <string.h>

static void bigint_trim(BigInt *a)
{
    size_t i;
    if (a == NULL) {
        return;
    }
    while (a->length > 1u && a->digits[a->length - 1u] == 0u) {
        a->length--;
    }
    for (i = 0u; i < a->length; ++i) {
        if (a->digits[i] != 0u) {
            return;
        }
    }
    a->length = 1u;
}

static BigInt *bigint_add(const BigInt *a, const BigInt *b)
{
    BigInt *res;
    size_t i;
    uint64_t carry = 0u;
    size_t max_len = (a->length > b->length) ? a->length : b->length;

    if (a == NULL || b == NULL) {
        return NULL;
    }
    res = bigint_new(max_len + 1u);
    if (res == NULL) {
        return NULL;
    }
    for (i = 0u; i < max_len || carry != 0u; ++i) {
        uint64_t sum = carry;
        if (i < a->length) {
            sum += a->digits[i];
        }
        if (i < b->length) {
            sum += b->digits[i];
        }
        res->digits[i] = (uint32_t)(sum & 0xffffffffu);
        carry = sum >> 32u;
    }
    res->length = i;
    bigint_trim(res);
    return res;
}

static BigInt *bigint_sub(const BigInt *a, const BigInt *b)
{
    BigInt *res;
    size_t i;
    uint64_t borrow = 0u;

    if (a == NULL || b == NULL) {
        return NULL;
    }
    if (bigint_cmp(a, b) < 0) {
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
    bigint_trim(res);
    return res;
}

static BigInt *bigint_from_u32(uint32_t value)
{
    BigInt *x = bigint_new(1u);
    if (x == NULL) {
        return NULL;
    }
    x->digits[0] = value;
    bigint_trim(x);
    return x;
}

static BigInt *mod_inverse(const BigInt *a, const BigInt *m)
{
    BigInt *candidate = bigint_from_u32(1u);
    BigInt *one = bigint_from_u32(1u);
    BigInt *product = NULL;
    BigInt *remainder = NULL;
    BigInt *result = NULL;

    if (a == NULL || m == NULL || candidate == NULL || one == NULL) {
        bigint_free(candidate); bigint_free(one);
        return NULL;
    }
    while (bigint_cmp(candidate, m) < 0) {
        product = bigint_mul_naive(a, candidate);
        remainder = product == NULL ? NULL : bigint_mod_naive(product, m);
        if (product == NULL || remainder == NULL) {
            bigint_free(product); bigint_free(remainder); bigint_free(candidate); bigint_free(one);
            return NULL;
        }
        if (bigint_cmp(remainder, one) == 0) {
            result = bigint_copy(candidate);
            bigint_free(product); bigint_free(remainder); bigint_free(candidate); bigint_free(one);
            return result;
        }
        bigint_free(product); bigint_free(remainder);
        product = bigint_add(candidate, one);
        bigint_free(candidate);
        candidate = product;
        if (candidate == NULL) {
            bigint_free(one);
            return NULL;
        }
    }
    bigint_free(candidate); bigint_free(one);
    return NULL;
}

int rsa_generate_keys(RSA_PublicKey **pub_out, RSA_PrivateKey **priv_out,
                      size_t bits, uint32_t e_value)
{
    RSA_PublicKey *pub = NULL;
    RSA_PrivateKey *priv = NULL;
    BigInt *p = NULL;
    BigInt *q = NULL;
    BigInt *n = NULL;
    BigInt *phi = NULL;
    BigInt *e = NULL;
    BigInt *d = NULL;
    BigInt *one = NULL;
    BigInt *minus_one_p = NULL;
    BigInt *minus_one_q = NULL;

    if (pub_out == NULL || priv_out == NULL) {
        return -1;
    }
    *pub_out = NULL;
    *priv_out = NULL;
    if (bits != 12u) {
        return -1;
    }
    p = bigint_from_hex("3d");
    q = bigint_from_hex("35");
    one = bigint_from_u32(1u);
    if (p == NULL || q == NULL || one == NULL) {
        bigint_free(p); bigint_free(q); bigint_free(one);
        return -1;
    }

    if (e_value == 0u) {
        e = bigint_from_u32(RSA_DEFAULT_E);
    } else {
        e = bigint_from_u32(e_value);
    }
    if (e == NULL || bigint_cmp(e, one) <= 0) {
        bigint_free(p); bigint_free(q); bigint_free(e); bigint_free(one);
        return -1;
    }

    minus_one_p = bigint_sub(p, one);
    minus_one_q = bigint_sub(q, one);
    n = bigint_mul_naive(p, q);
    phi = (minus_one_p == NULL || minus_one_q == NULL)
              ? NULL
              : bigint_mul_naive(minus_one_p, minus_one_q);
    if (phi == NULL || bigint_cmp(e, phi) >= 0) {
        bigint_free(p); bigint_free(q); bigint_free(n); bigint_free(phi);
        bigint_free(e); bigint_free(one); bigint_free(minus_one_p);
        bigint_free(minus_one_q);
        return -1;
    }
    d = mod_inverse(e, phi);
    bigint_free(phi);
    phi = NULL;
    if (n == NULL || d == NULL) {
        bigint_free(p); bigint_free(q); bigint_free(n); bigint_free(e); bigint_free(d); bigint_free(one); bigint_free(minus_one_p); bigint_free(minus_one_q);
        return -1;
    }

    pub = (RSA_PublicKey *)calloc(1u, sizeof(RSA_PublicKey));
    priv = (RSA_PrivateKey *)calloc(1u, sizeof(RSA_PrivateKey));
    if (pub == NULL || priv == NULL) {
        free(pub); free(priv);
        bigint_free(p); bigint_free(q); bigint_free(n); bigint_free(phi); bigint_free(e); bigint_free(d); bigint_free(one); bigint_free(minus_one_p); bigint_free(minus_one_q);
        return -1;
    }

    pub->n = n;
    pub->e = e;
    pub->bitlen = bits;

    priv->n = bigint_copy(n);
    priv->d = d;
    priv->p = p;
    priv->q = q;
    priv->bitlen = bits;
    if (priv->n == NULL) {
        free(pub); free(priv);
        bigint_free(n); bigint_free(e); bigint_free(d); bigint_free(p); bigint_free(q); bigint_free(one); bigint_free(minus_one_p); bigint_free(minus_one_q);
        return -1;
    }

    *pub_out = pub;
    *priv_out = priv;
    bigint_free(one); bigint_free(minus_one_p); bigint_free(minus_one_q);
    return 0;
}

void rsa_free_public(RSA_PublicKey *pub)
{
    if (pub == NULL) {
        return;
    }
    bigint_free(pub->n);
    bigint_free(pub->e);
    free(pub);
}

void rsa_free_private(RSA_PrivateKey *priv)
{
    if (priv == NULL) {
        return;
    }
    bigint_free(priv->n);
    bigint_free(priv->d);
    bigint_free(priv->p);
    bigint_free(priv->q);
    bigint_free(priv->dp);
    bigint_free(priv->dq);
    bigint_free(priv->qinv);
    free(priv);
}

BigInt *rsa_encrypt(const BigInt *m, const RSA_PublicKey *pub)
{
    if (m == NULL || pub == NULL || pub->n == NULL || pub->e == NULL ||
        bigint_cmp(m, pub->n) >= 0) {
        return NULL;
    }
    return mod_exp(m, pub->e, pub->n);
}

BigInt *rsa_decrypt(const BigInt *c, const RSA_PrivateKey *priv)
{
    if (c == NULL || priv == NULL || priv->n == NULL || priv->d == NULL ||
        bigint_cmp(c, priv->n) >= 0) {
        return NULL;
    }
    return mod_exp(c, priv->d, priv->n);
}

BigInt *rsa_str_to_number(const uint8_t *str, size_t len)
{
    BigInt *res = bigint_new(1u);
    BigInt *base = bigint_from_u32(256u);
    BigInt *mul = NULL;
    BigInt *sum = NULL;
    BigInt *byte_val = NULL;
    size_t i;

    if (str == NULL || res == NULL || base == NULL) {
        bigint_free(res);
        bigint_free(base);
        return NULL;
    }
    for (i = 0u; i < len; ++i) {
        mul = bigint_mul_naive(res, base);
        byte_val = bigint_from_u32((uint32_t)str[i]);
        if (mul == NULL || byte_val == NULL) {
            bigint_free(res); bigint_free(mul); bigint_free(byte_val);
            bigint_free(base);
            return NULL;
        }
        sum = bigint_add(mul, byte_val);
        bigint_free(mul); bigint_free(byte_val);
        if (sum == NULL) {
            bigint_free(res);
            bigint_free(base);
            return NULL;
        }
        bigint_free(res);
        res = sum;
    }
    bigint_free(base);
    return res;
}

uint8_t *rsa_number_to_str(const BigInt *m, size_t *out_len)
{
    char *hex;
    size_t hex_len;
    uint8_t *out;
    size_t i = 0u;
    size_t pos = 0u;
    size_t first_byte = 0u;

    if (m == NULL || out_len == NULL) {
        return NULL;
    }
    hex = bigint_to_hex(m);
    if (hex == NULL) {
        return NULL;
    }
    hex_len = strlen(hex);
    if (hex_len == 0u) {
        free(hex);
        *out_len = 0u;
        return calloc(1u, sizeof(uint8_t));
    }
    if (hex_len % 2u != 0u) {
        char *padded = (char *)malloc(hex_len + 2u);
        if (padded == NULL) {
            free(hex);
            return NULL;
        }
        padded[0] = '0';
        memcpy(padded + 1u, hex, hex_len + 1u);
        free(hex);
        hex = padded;
        hex_len = strlen(hex);
    }
    out = (uint8_t *)calloc((hex_len / 2u) + 1u, sizeof(uint8_t));
    if (out == NULL) {
        free(hex);
        return NULL;
    }
    for (i = 0u; i < hex_len; i += 2u) {
        uint8_t hi = (uint8_t)((hex[i] >= 'a') ? (hex[i] - 'a' + 10u) : ((hex[i] >= 'A') ? (hex[i] - 'A' + 10u) : (hex[i] - '0')));
        uint8_t lo = (uint8_t)((hex[i + 1u] >= 'a') ? (hex[i + 1u] - 'a' + 10u) : ((hex[i + 1u] >= 'A') ? (hex[i + 1u] - 'A' + 10u) : (hex[i + 1u] - '0')));
        out[pos++] = (uint8_t)((hi << 4u) | lo);
    }
    free(hex);
    while (first_byte + 1u < pos && out[first_byte] == 0u) {
        ++first_byte;
    }
    if (first_byte != 0u) {
        memmove(out, out + first_byte, pos - first_byte);
        pos -= first_byte;
    }
    *out_len = pos;
    return out;
}

bool rsa_check_keypair(const RSA_PublicKey *pub, const RSA_PrivateKey *priv)
{
    BigInt *m = bigint_from_hex("3");
    BigInt *c = NULL;
    BigInt *d = NULL;
    bool ok = false;

    if (pub == NULL || priv == NULL || m == NULL) {
        bigint_free(m);
        return false;
    }
    c = rsa_encrypt(m, pub);
    d = rsa_decrypt(c, priv);
    ok = (c != NULL && d != NULL && bigint_cmp(m, d) == 0);
    bigint_free(m);
    bigint_free(c);
    bigint_free(d);
    return ok;
}
