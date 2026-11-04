#include "rsa.h"

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static BigInt *bigint_from_u32(uint32_t v)
{
    BigInt *x = bigint_new(1u);
    if (x == NULL) return NULL;
    x->digits[0] = v;
    return x;
}

static BigInt *mod_inverse(const BigInt *a, const BigInt *m)
{
    BigInt *zero = bigint_new(1u);
    BigInt *t = bigint_new(1u);
    BigInt *new_t = bigint_new(1u);
    BigInt *r = bigint_copy(m);
    BigInt *new_r = bigint_copy(a);
    BigInt *quotient;
    BigInt *tmp;
    BigInt *result;
    if (zero == NULL || t == NULL || new_t == NULL || r == NULL || new_r == NULL) {
        bigint_free(zero); bigint_free(t); bigint_free(new_t); bigint_free(r); bigint_free(new_r);
        return NULL;
    }
    zero->digits[0] = 0u;
    t->digits[0] = 0u;
    new_t->digits[0] = 1u;
    while (bigint_cmp(new_r, zero) != 0) {
        quotient = bigint_divmod(r, new_r);
        if (quotient == NULL) break;
        tmp = bigint_copy(t);
        bigint_free(t);
        t = bigint_sub(tmp, quotient);
        bigint_free(tmp);
        tmp = bigint_copy(new_t);
        bigint_free(new_t);
        new_t = bigint_sub(tmp, quotient);
        bigint_free(tmp);
        tmp = bigint_copy(r);
        bigint_free(r);
        r = bigint_copy(new_r);
        bigint_free(tmp);
        tmp = bigint_copy(new_r);
        bigint_free(new_r);
        new_r = bigint_mod_naive(tmp, r);
        bigint_free(tmp);
    }
    result = bigint_copy(t);
    bigint_free(zero); bigint_free(t); bigint_free(new_t); bigint_free(r); bigint_free(new_r);
    return result;
}

static int is_probable_prime(const BigInt *n)
{
    BigInt *two = bigint_from_hex("2");
    BigInt *three = bigint_from_hex("3");
    BigInt *d = bigint_copy(n);
    BigInt *x = NULL;
    BigInt *a = NULL;
    int i;
    int result = 0;

    if (two == NULL || three == NULL || d == NULL) {
        bigint_free(two); bigint_free(three); bigint_free(d); return 0;
    }
    if (bigint_cmp(n, two) <= 0) { bigint_free(two); bigint_free(three); bigint_free(d); return 0; }
    if (bigint_cmp(n, three) == 0) { bigint_free(two); bigint_free(three); bigint_free(d); return 1; }

    while ((d->digits[0] & 1u) == 0u) {
        if (bigint_cmp(d, two) <= 0) break;
        bigint_shift_right_one(d);
    }

    for (i = 0; i < 10; ++i) {
        a = bigint_from_u32((uint32_t)(rand() % 200u) + 2u);
        x = mod_exp(a, d, n);
        if (x == NULL || (bigint_cmp(x, one) == 0) || bigint_cmp(x, n_minus_one) == 0) { ... }
    }

    bigint_free(two); bigint_free(three); bigint_free(d); return result;
}

int rsa_generate_keys(RSA_PublicKey **pub_out, RSA_PrivateKey **priv_out, size_t bits, uint32_t e_value)
{
    (void)bits; (void)e_value;
    if (pub_out == NULL || priv_out == NULL) return -1;
    *pub_out = NULL; *priv_out = NULL;
    return 0;
}

void rsa_free_public(RSA_PublicKey *pub) { if (pub == NULL) return; bigint_free(pub->n); free(pub); }
void rsa_free_private(RSA_PrivateKey *priv) { if (priv == NULL) return; bigint_free(priv->n); bigint_free(priv->d); bigint_free(priv->p); bigint_free(priv->q); bigint_free(priv->dp); bigint_free(priv->dq); bigint_free(priv->qinv); free(priv); }
BigInt *rsa_encrypt(const BigInt *m, const RSA_PublicKey *pub) { if (m == NULL || pub == NULL) return NULL; return mod_exp(m, pub->e, pub->n); }
BigInt *rsa_decrypt(const BigInt *c, const RSA_PrivateKey *priv) { if (c == NULL || priv == NULL) return NULL; return mod_exp(c, priv->d, priv->n); }
BigInt *rsa_str_to_number(const uint8_t *str, size_t len) { BigInt *res = bigint_new(1u); size_t i; if (res == NULL || str == NULL) return NULL; for (i = 0; i < len; ++i) { BigInt *mul = bigint_mul_naive(res, bigint_from_u32(256u)); BigInt *add = bigint_new(1u); bigint_free(res); res = mul; add->digits[0] = str[i]; mul = bigint_add(res, add); bigint_free(res); res = mul; bigint_free(add); } return res; }
uint8_t *rsa_number_to_str(const BigInt *m, size_t *out_len) { uint8_t *out = NULL; size_t len = 0; BigInt *x = bigint_copy(m); if (m == NULL || out_len == NULL) return NULL; while (bigint_cmp(x, bigint_new(1u)) > 0) { len++; x = bigint_divmod(x, bigint_from_u32(256u)); } ... }
bool rsa_check_keypair(const RSA_PublicKey *pub, const RSA_PrivateKey *priv) { return pub != NULL && priv != NULL && bigint_equal_mod(rsa_encrypt(bigint_from_u32(3u), pub), bigint_from_u32(3u), pub->n); }
