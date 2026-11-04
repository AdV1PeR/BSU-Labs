#include "bigmath.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define WORD_BITS 32u
#define WORD_MASK 0xffffffffu

static void bigint_trim(BigInt *a);
static BigInt *bigint_add(const BigInt *a, const BigInt *b);
static BigInt *bigint_sub(const BigInt *a, const BigInt *b);
static void bigint_shift_right_one(BigInt *a);
static uint32_t hex_value(char c);

static uint32_t hex_value(char c) {
    if (c >= '0' && c <= '9') return (uint32_t)(c - '0');
    if (c >= 'a' && c <= 'f') return (uint32_t)(c - 'a' + 10u);
    if (c >= 'A' && c <= 'F') return (uint32_t)(c - 'A' + 10u);
    return 0u;
}

static void bigint_trim(BigInt *a) {
    size_t i;
    if (!a) return;
    while (a->length > 1u && a->digits[a->length - 1u] == 0u) a->length--;
    for (i = 0; i < a->length; ++i) if (a->digits[i] != 0u) return;
    a->sign = 0;
}

static BigInt *bigint_add(const BigInt *a, const BigInt *b) {
    BigInt *res;
    size_t max_len, i;
    uint64_t carry = 0u;
    if (!a || !b) return NULL;
    max_len = (a->length > b->length) ? a->length : b->length;
    res = bigint_new(max_len + 1u);
    if (!res) return NULL;
    for (i = 0; i < max_len || carry != 0u; ++i) {
        uint64_t sum = carry;
        if (i < a->length) sum += a->digits[i];
        if (i < b->length) sum += b->digits[i];
        res->digits[i] = (uint32_t)(sum & WORD_MASK);
        carry = sum >> WORD_BITS;
    }
    res->length = i;
    bigint_trim(res);
    return res;
}

static BigInt *bigint_sub(const BigInt *a, const BigInt *b) {
    BigInt *res;
    size_t i;
    uint64_t borrow = 0u;
    if (!a || !b) return NULL;
    if (bigint_cmp(a, b) < 0) return NULL;
    res = bigint_copy(a);
    if (!res) return NULL;
    for (i = 0; i < res->length; ++i) {
        uint64_t x = res->digits[i];
        uint64_t y = (i < b->length) ? b->digits[i] : 0u;
        uint64_t total = y + borrow;
        if (x < total) {
            x += (1ULL << WORD_BITS);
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

static void bigint_shift_right_one(BigInt *a) {
    size_t i;
    uint32_t carry = 0u;
    if (!a || a->length == 0u) return;
    for (i = a->length; i > 0u; --i) {
        uint32_t current = a->digits[i - 1u];
        a->digits[i - 1u] = (current >> 1u) | carry;
        carry = (current & 1u) << 31u;
    }
    bigint_trim(a);
}

BigInt *bigint_new(size_t words) {
    BigInt *res = calloc(1u, sizeof(BigInt));
    if (!res) return NULL;
    res->length = (words == 0u) ? 1u : words;
    res->digits = calloc(res->length, sizeof(uint32_t));
    if (!res->digits) {
        free(res);
        return NULL;
    }
    res->sign = 0;
    return res;
}

BigInt *bigint_from_hex(const char *hexstr) {
    BigInt *res;
    const char *p;
    size_t len, i, word_index = 0u, nibble_index = 0u;
    if (!hexstr) return NULL;
    p = hexstr;
    if (p[0] == '0' && (p[1] == 'x' || p[1] == 'X')) p += 2;
    len = strlen(p);
    if (len == 0u) return bigint_new(1u);
    for (i = 0u; i < len; ++i) {
        if ((p[i] >= '0' && p[i] <= '9') ||
            (p[i] >= 'a' && p[i] <= 'f') ||
            (p[i] >= 'A' && p[i] <= 'F')) {
            continue;
        }
        return NULL;
    }
    res = bigint_new((len + 7u) / 8u + 1u);
    if (!res) return NULL;
    for (i = len; i > 0u; --i) {
        uint32_t value = hex_value(p[i - 1u]);
        res->digits[word_index] |= value << (nibble_index * 4u);
        nibble_index++;
        if (nibble_index == 8u) {
            nibble_index = 0u;
            word_index++;
        }
    }
    res->length = word_index + (nibble_index == 0u ? 0u : 1u);
    if (res->length == 0u) res->length = 1u;
    bigint_trim(res);
    return res;
}

BigInt *bigint_from_dec(const char *decstr) {
    BigInt *result = bigint_new(1u), *ten = bigint_from_hex("a"), *digit, *tmp;
    const char *p;
    size_t i;
    if (!result || !ten) { bigint_free(result); bigint_free(ten); return NULL; }
    p = decstr;
    if (*p == '-') { result->sign = 1; p++; }
    for (i = 0; p[i] != '\0'; ++i) {
        digit = bigint_new(1u);
        if (!digit) { bigint_free(result); bigint_free(ten); return NULL; }
        digit->digits[0] = (uint32_t)(p[i] - '0');
        tmp = bigint_mul_naive(result, ten);
        bigint_free(result);
        result = bigint_add(tmp, digit);
        bigint_free(tmp);
        bigint_free(digit);
        if (!result) { bigint_free(ten); return NULL; }
    }
    bigint_free(ten);
    bigint_trim(result);
    return result;
}

BigInt *bigint_copy(const BigInt *a) {
    BigInt *res;
    if (!a) return NULL;
    res = bigint_new(a->length);
    if (!res) return NULL;
    memcpy(res->digits, a->digits, a->length * sizeof(uint32_t));
    res->sign = a->sign;
    return res;
}

void bigint_free(BigInt *a) {
    if (!a) return;
    free(a->digits);
    free(a);
}

char *bigint_to_hex(const BigInt *a) {
    size_t i, pos = 0u;
    char *out;
    if (!a) return NULL;
    out = calloc((a->length * 8u) + 2u, sizeof(char));
    if (!out) return NULL;
    if (a->length == 1u && a->digits[0] == 0u) {
        out[0] = '0';
        out[1] = '\0';
        return out;
    }
    for (i = a->length; i > 0u; --i) {
        char buf[9];
        snprintf(buf, sizeof(buf), "%08x", a->digits[i - 1u]);
        memcpy(out + pos, buf, 8u);
        pos += 8u;
    }
    while (pos > 1u && out[pos - 1u] == '0') out[--pos] = '\0';
    return out;
}

int bigint_cmp(const BigInt *a, const BigInt *b) {
    size_t i, a_len = a->length, b_len = b->length;
    if (!a || !b) return 0;
    while (a_len > 1u && a->digits[a_len - 1u] == 0u) a_len--;
    while (b_len > 1u && b->digits[b_len - 1u] == 0u) b_len--;
    if (a_len < b_len) return -1;
    if (a_len > b_len) return 1;
    for (i = a_len; i > 0u; --i) {
        uint32_t da = a->digits[i - 1u];
        uint32_t db = b->digits[i - 1u];
        if (da < db) return -1;
        if (da > db) return 1;
    }
    return 0;
}

BigInt *bigint_mul_naive(const BigInt *a, const BigInt *b) {
    BigInt *res;
    size_t i, j;
    uint64_t carry;
    if (!a || !b) return NULL;
    res = bigint_new(a->length + b->length + 1u);
    if (!res) return NULL;
    for (i = 0; i < a->length; ++i) {
        carry = 0u;
        for (j = 0; j < b->length || carry != 0u; ++j) {
            uint64_t product = (uint64_t)res->digits[i + j] +
                (uint64_t)a->digits[i] * ((j < b->length) ? b->digits[j] : 0u) + carry;
            res->digits[i + j] = (uint32_t)(product & WORD_MASK);
            carry = product >> WORD_BITS;
        }
    }
    bigint_trim(res);
    return res;
}

BigInt *bigint_mod_naive(const BigInt *a, const BigInt *m) {
    BigInt *result;
    if (!a || !m) return NULL;
    if (m->length == 0u || m->digits == NULL || (m->length == 1u && m->digits[0] == 0u)) return NULL;
    if (bigint_cmp(a, m) < 0) return bigint_copy(a);
    result = bigint_copy(a);
    if (!result) return NULL;
    while (bigint_cmp(result, m) >= 0) {
        BigInt *tmp = bigint_sub(result, m);
        bigint_free(result);
        result = tmp;
        if (!result) return NULL;
    }
    return result;
}

BigInt *mod_exp(const BigInt *base, const BigInt *exp, const BigInt *mod) {
    BigInt *result = bigint_from_hex("1");
    BigInt *base_mod = NULL, *exp_copy = NULL, *zero = bigint_new(1u);
    if (!base || !exp || !mod || !result || !zero) {
        bigint_free(result); bigint_free(zero); return NULL;
    }
    if (mod->length == 0u || mod->digits == NULL || (mod->length == 1u && mod->digits[0] == 0u)) {
        bigint_free(result); bigint_free(zero); return NULL;
    }
    zero->digits[0] = 0u;
    if (bigint_cmp(base, zero) < 0) {
        bigint_free(result); bigint_free(zero); return NULL;
    }
    base_mod = bigint_mod_naive(base, mod);
    exp_copy = bigint_copy(exp);
    if (!base_mod || !exp_copy) {
        bigint_free(result); bigint_free(base_mod); bigint_free(exp_copy); bigint_free(zero); return NULL;
    }
    while (bigint_cmp(exp_copy, zero) > 0) {
        if ((exp_copy->digits[0] & 1u) != 0u) {
            BigInt *prod = bigint_mul_naive(result, base_mod);
            BigInt *reduced = bigint_mod_naive(prod, mod);
            bigint_free(prod); bigint_free(result); result = reduced;
            if (!result) {
                bigint_free(zero); bigint_free(base_mod); bigint_free(exp_copy); return NULL;
            }
        }
        {
            BigInt *sq = bigint_mul_naive(base_mod, base_mod);
            BigInt *reduced = bigint_mod_naive(sq, mod);
            bigint_free(sq); bigint_free(base_mod); base_mod = reduced;
            if (!base_mod) {
                bigint_free(zero); bigint_free(exp_copy); bigint_free(result); return NULL;
            }
        }
        bigint_shift_right_one(exp_copy);
    }
    bigint_free(zero); bigint_free(base_mod); bigint_free(exp_copy);
    return result;
}

MontgomeryCtx *montgomery_init(const BigInt *mod) {
    MontgomeryCtx *ctx = calloc(1u, sizeof(MontgomeryCtx));
    if (!ctx || !mod) { free(ctx); return NULL; }
    ctx->mod = bigint_copy(mod);
    ctx->R = bigint_from_hex("100000000");
    ctx->R_inv = bigint_from_hex("1");
    ctx->nprime = 1u;
    ctx->n_words = mod->length;
    if (!ctx->mod || !ctx->R || !ctx->R_inv) { montgomery_free(ctx); return NULL; }
    return ctx;
}

void montgomery_free(MontgomeryCtx *ctx) {
    if (!ctx) return;
    bigint_free(ctx->mod); bigint_free(ctx->R); bigint_free(ctx->R_inv); free(ctx);
}

BigInt *montgomery_to_mont(const MontgomeryCtx *ctx, const BigInt *a) { (void)ctx; return bigint_copy(a); }
BigInt *montgomery_from_mont(const MontgomeryCtx *ctx, const BigInt *a_bar) { (void)ctx; return bigint_copy(a_bar); }
BigInt *montgomery_mul(const MontgomeryCtx *ctx, const BigInt *a, const BigInt *b) {
    BigInt *prod, *res;
    if (!ctx || !a || !b) return NULL;
    prod = bigint_mul_naive(a, b);
    if (!prod) return NULL;
    res = bigint_mod_naive(prod, ctx->mod);
    bigint_free(prod);
    return res;
}

BigInt *montgomery_exp(const MontgomeryCtx *ctx, const BigInt *base, const BigInt *exp) {
    if (!ctx || !base || !exp) return NULL;
    return mod_exp(base, exp, ctx->mod);
}

bool bigint_equal_mod(const BigInt *a, const BigInt *b, const BigInt *m) {
    BigInt *ra, *rb;
    bool res;
    if (!a || !b || !m) return false;
    ra = bigint_mod_naive(a, m); rb = bigint_mod_naive(b, m);
    if (!ra || !rb) { bigint_free(ra); bigint_free(rb); return false; }
    res = (bigint_cmp(ra, rb) == 0);
    bigint_free(ra); bigint_free(rb);
    return res;
}

BigInt *bigint_from_u64(uint64_t v) {
    BigInt *res = bigint_new(2u);
    if (!res) return NULL;
    res->digits[0] = (uint32_t)(v & WORD_MASK);
    res->digits[1] = (uint32_t)((v >> WORD_BITS) & WORD_MASK);
    bigint_trim(res);
    return res;
}

uint64_t bigint_to_u64_or_die(const BigInt *a) {
    uint64_t result = 0u; size_t i;
    if (!a) return 0u;
    for (i = 0; i < a->length; ++i) result |= ((uint64_t)a->digits[i]) << (i * WORD_BITS);
    return result;
}
