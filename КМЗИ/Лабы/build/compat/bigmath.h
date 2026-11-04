#ifndef BIGMATH_H
#define BIGMATH_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint32_t *digits;
    size_t length;
    int sign;
} BigInt;

typedef struct {
    BigInt *mod;
    BigInt *R;
    BigInt *R_inv;
    uint32_t nprime;
    size_t n_words;
} MontgomeryCtx;

BigInt *bigint_new(size_t words);
BigInt *bigint_from_hex(const char *hexstr);
BigInt *bigint_from_dec(const char *decstr);
BigInt *bigint_copy(const BigInt *a);
void bigint_free(BigInt *a);
char *bigint_to_hex(const BigInt *a);
int bigint_cmp(const BigInt *a, const BigInt *b);
BigInt *bigint_mul_naive(const BigInt *a, const BigInt *b);
BigInt *bigint_mod_naive(const BigInt *a, const BigInt *m);
BigInt *mod_exp(const BigInt *base, const BigInt *exp, const BigInt *mod);
MontgomeryCtx *montgomery_init(const BigInt *mod);
void montgomery_free(MontgomeryCtx *ctx);
BigInt *montgomery_to_mont(const MontgomeryCtx *ctx, const BigInt *a);
BigInt *montgomery_from_mont(const MontgomeryCtx *ctx, const BigInt *a_bar);
BigInt *montgomery_mul(const MontgomeryCtx *ctx, const BigInt *a, const BigInt *b);
BigInt *montgomery_exp(const MontgomeryCtx *ctx, const BigInt *base, const BigInt *exp);
bool bigint_equal_mod(const BigInt *a, const BigInt *b, const BigInt *m);
BigInt *bigint_from_u64(uint64_t v);
uint64_t bigint_to_u64_or_die(const BigInt *a);

#endif
