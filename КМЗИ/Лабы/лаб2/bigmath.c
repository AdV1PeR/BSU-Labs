#include "bigmath.h"

#include <stdbool.h>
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
static int bigint_is_zero(const BigInt *a);
static int bigint_is_valid(const BigInt *a);
static int bigint_cmp_abs(const BigInt *a, const BigInt *b);

static uint32_t hex_value(char c)
{
    if (c >= '0' && c <= '9') return (uint32_t)(c - '0');
    if (c >= 'a' && c <= 'f') return (uint32_t)(c - 'a' + 10u);
    if (c >= 'A' && c <= 'F') return (uint32_t)(c - 'A' + 10u);
    return 0u;
}

static int bigint_is_valid(const BigInt *a)
{
    return a != NULL && a->digits != NULL && a->length > 0u;
}

static int bigint_is_zero(const BigInt *a)
{
    size_t i;
    if (!bigint_is_valid(a)) return 0;
    for (i = 0u; i < a->length; ++i) {
        if (a->digits[i] != 0u) return 0;
    }
    return 1;
}

static int bigint_cmp_abs(const BigInt *a, const BigInt *b)
{
    size_t a_len = a->length;
    size_t b_len = b->length;
    size_t i;

    while (a_len > 1u && a->digits[a_len - 1u] == 0u) --a_len;
    while (b_len > 1u && b->digits[b_len - 1u] == 0u) --b_len;
    if (a_len < b_len) return -1;
    if (a_len > b_len) return 1;
    for (i = a_len; i > 0u; --i) {
        if (a->digits[i - 1u] < b->digits[i - 1u]) return -1;
        if (a->digits[i - 1u] > b->digits[i - 1u]) return 1;
    }
    return 0;
}

static void bigint_trim(BigInt *a)
{
    size_t i;
    if (a == NULL) {
        return;
    }
    while (a->length > 1u && a->digits[a->length - 1u] == 0u) {
        a->length--;
    }
    for (i = 0; i < a->length; ++i) {
        if (a->digits[i] != 0u) {
            return;
        }
    }
    a->sign = 0;
}

static BigInt *bigint_add(const BigInt *a, const BigInt *b)
{
    BigInt *res;
    size_t max_len;
    size_t i;
    uint64_t carry = 0u;

    if (a == NULL || b == NULL) {
        return NULL;
    }
    max_len = a->length > b->length ? a->length : b->length;
    if (max_len == SIZE_MAX) return NULL;
    res = bigint_new(max_len + 1u);
    if (res == NULL) {
        return NULL;
    }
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

static void bigint_shift_right_one(BigInt *a)
{
    size_t i;
    uint32_t carry = 0u;
    if (a == NULL || a->length == 0u) return;

    for (i = a->length; i > 0u; --i) {
        uint32_t current = a->digits[i - 1u];
        a->digits[i - 1u] = (current >> 1u) | carry;
        carry = (current & 1u) << 31u;
    }
    bigint_trim(a);
}

BigInt *bigint_new(size_t words)
{
    BigInt *res = (BigInt *)calloc(1u, sizeof(BigInt));
    if (res == NULL) return NULL;
    res->length = (words == 0u) ? 1u : words;
    res->digits = (uint32_t *)calloc(res->length, sizeof(uint32_t));
    if (res->digits == NULL) {
        free(res);
        return NULL;
    }
    res->sign = 0;
    return res;
}

BigInt *bigint_from_hex(const char *hexstr)
{
    BigInt *res;
    const char *p;
    size_t len;
    size_t i;
    size_t word_index = 0u;
    size_t nibble_index = 0u;

    if (hexstr == NULL) return NULL;
    p = hexstr;
    if (p[0] == '0' && (p[1] == 'x' || p[1] == 'X')) p += 2;

    len = strlen(p);
    if (len == 0u) return NULL;
    for (i = 0u; i < len; ++i) {
        if (!((p[i] >= '0' && p[i] <= '9') ||
              (p[i] >= 'a' && p[i] <= 'f') ||
              (p[i] >= 'A' && p[i] <= 'F'))) {
            return NULL;
        }
    }

    res = bigint_new((len + 7u) / 8u + 1u);
    if (res == NULL) return NULL;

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

BigInt *bigint_from_dec(const char *decstr)
{
    BigInt *result;
    BigInt *ten;
    const char *p;
    size_t i;
    int negative = 0;

    if (decstr == NULL) return NULL;
    p = decstr;
    if (*p == '-' || *p == '+') {
        negative = (*p == '-');
        ++p;
    }
    if (*p == '\0') return NULL;
    for (i = 0u; p[i] != '\0'; ++i) {
        if (p[i] < '0' || p[i] > '9') return NULL;
    }

    result = bigint_new(1u);
    ten = bigint_from_hex("a");
    if (result == NULL || ten == NULL) {
        bigint_free(result);
        bigint_free(ten);
        return NULL;
    }

    for (i = 0; p[i] != '\0'; ++i) {
        BigInt *digit = bigint_new(1u);
        BigInt *tmp;
        if (digit == NULL) {
            bigint_free(result);
            bigint_free(ten);
            return NULL;
        }
        digit->digits[0] = (uint32_t)(p[i] - '0');
        tmp = bigint_mul_naive(result, ten);
        bigint_free(result);
        result = bigint_add(tmp, digit);
        bigint_free(tmp);
        bigint_free(digit);
        if (result == NULL) {
            bigint_free(ten);
            return NULL;
        }
    }

    bigint_free(ten);
    bigint_trim(result);
    result->sign = negative && !bigint_is_zero(result);
    return result;
}

BigInt *bigint_copy(const BigInt *a)
{
    BigInt *res;
    if (!bigint_is_valid(a) || a->length > SIZE_MAX / sizeof(uint32_t)) {
        return NULL;
    }
    res = bigint_new(a->length);
    if (res == NULL) return NULL;
    memcpy(res->digits, a->digits, a->length * sizeof(uint32_t));
    res->sign = a->sign;
    return res;
}

void bigint_free(BigInt *a)
{
    if (a == NULL) return;
    free(a->digits);
    free(a);
}

char *bigint_to_hex(const BigInt *a)
{
    size_t i;
    size_t pos = 0u;
    char *out;
    size_t cap;

    if (!bigint_is_valid(a) ||
        a->length > (SIZE_MAX - 3u) / 8u) return NULL;
    cap = (a->length * 8u) + (a->sign != 0 ? 2u : 1u);
    out = (char *)calloc(cap, sizeof(char));
    if (out == NULL) return NULL;
    if (bigint_is_zero(a)) {
        out[0] = '0';
        return out;
    }
    if (a->sign != 0) out[pos++] = '-';
    i = a->length;
    while (i > 1u && a->digits[i - 1u] == 0u) --i;
    pos += (size_t)snprintf(out + pos, cap - pos, "%x", a->digits[i - 1u]);
    while (i > 1u) {
        --i;
        pos += (size_t)snprintf(out + pos, cap - pos, "%08x",
                                a->digits[i - 1u]);
    }
    return out;
}

int bigint_cmp(const BigInt *a, const BigInt *b)
{
    int comparison;
    if (!bigint_is_valid(a) || !bigint_is_valid(b)) return 0;
    if (a->sign != b->sign) return a->sign != 0 ? -1 : 1;
    comparison = bigint_cmp_abs(a, b);
    return a->sign != 0 ? -comparison : comparison;
}

BigInt *bigint_mul_naive(const BigInt *a, const BigInt *b)
{
    BigInt *res;
    size_t i;
    size_t j;
    uint64_t carry;

    if (!bigint_is_valid(a) || !bigint_is_valid(b)) return NULL;
    if (a->length > SIZE_MAX - b->length - 1u) return NULL;
    res = bigint_new(a->length + b->length + 1u);
    if (res == NULL) return NULL;
    for (i = 0; i < a->length; ++i) {
        carry = 0u;
        for (j = 0; j < b->length || carry != 0u; ++j) {
            uint64_t product = (uint64_t)res->digits[i + j] +
                               (uint64_t)a->digits[i] * ((j < b->length) ? b->digits[j] : 0u) +
                               carry;
            res->digits[i + j] = (uint32_t)(product & WORD_MASK);
            carry = product >> WORD_BITS;
        }
    }
    res->sign = (a->sign != b->sign) ? 1 : 0;
    bigint_trim(res);
    return res;
}

BigInt *bigint_mod_naive(const BigInt *a, const BigInt *m)
{
    BigInt *result;
    size_t mod_words;
    size_t i;
    int negative;

    if (!bigint_is_valid(a) || !bigint_is_valid(m) || m->sign != 0 ||
        bigint_is_zero(m)) return NULL;

    mod_words = m->length;
    while (mod_words > 1u && m->digits[mod_words - 1u] == 0u) --mod_words;
    if (mod_words == SIZE_MAX) return NULL;
    result = bigint_new(mod_words + 1u);
    if (result == NULL) return NULL;
    result->length = mod_words + 1u;
    negative = a->sign != 0;

    for (i = a->length; i > 0u; --i) {
        unsigned bit;
        for (bit = 32u; bit > 0u; --bit) {
            uint64_t carry = (uint64_t)((a->digits[i - 1u] >> (bit - 1u)) & 1u);
            size_t j;
            for (j = 0u; j < result->length; ++j) {
                uint64_t value = ((uint64_t)result->digits[j] << 1u) | carry;
                result->digits[j] = (uint32_t)value;
                carry = value >> WORD_BITS;
            }
            if (bigint_cmp_abs(result, m) >= 0) {
                uint64_t borrow = 0u;
                for (j = 0u; j < result->length; ++j) {
                    uint64_t left = result->digits[j];
                    uint64_t right = j < mod_words ? m->digits[j] : 0u;
                    uint64_t subtrahend = right + borrow;
                    if (left < subtrahend) {
                        result->digits[j] =
                            (uint32_t)((left + (1ULL << WORD_BITS)) -
                                       subtrahend);
                        borrow = 1u;
                    } else {
                        result->digits[j] = (uint32_t)(left - subtrahend);
                        borrow = 0u;
                    }
                }
                if (borrow != 0u) {
                    bigint_free(result);
                    return NULL;
                }
            }
        }
    }

    bigint_trim(result);
    if (negative && !bigint_is_zero(result)) {
        BigInt *adjusted = bigint_sub(m, result);
        bigint_free(result);
        result = adjusted;
    }
    if (result != NULL) result->sign = 0;
    return result;
}

BigInt *mod_exp(const BigInt *base, const BigInt *exp, const BigInt *mod)
{
    BigInt *one = bigint_from_hex("1");
    BigInt *result = NULL;
    BigInt *base_mod = NULL;
    BigInt *exp_copy = NULL;
    BigInt *zero = bigint_new(1u);

    if (!bigint_is_valid(base) || !bigint_is_valid(exp) ||
        !bigint_is_valid(mod) || exp->sign != 0 || one == NULL ||
        zero == NULL) {
        bigint_free(one);
        bigint_free(result);
        bigint_free(zero);
        return NULL;
    }
    zero->digits[0] = 0u;
    result = bigint_mod_naive(one, mod);
    bigint_free(one);
    base_mod = bigint_mod_naive(base, mod);
    exp_copy = bigint_copy(exp);
    if (result == NULL || base_mod == NULL || exp_copy == NULL) {
        bigint_free(result);
        bigint_free(base_mod);
        bigint_free(exp_copy);
        bigint_free(zero);
        return NULL;
    }

    while (bigint_cmp(exp_copy, zero) > 0) {
        if ((exp_copy->digits[0] & 1u) != 0u) {
            BigInt *prod = bigint_mul_naive(result, base_mod);
            BigInt *reduced = prod == NULL ? NULL : bigint_mod_naive(prod, mod);
            bigint_free(prod);
            bigint_free(result);
            result = reduced;
            if (result == NULL) {
                bigint_free(base_mod);
                bigint_free(exp_copy);
                bigint_free(zero);
                return NULL;
            }
        }
        {
            BigInt *sq = bigint_mul_naive(base_mod, base_mod);
            BigInt *reduced = sq == NULL ? NULL : bigint_mod_naive(sq, mod);
            bigint_free(sq);
            bigint_free(base_mod);
            base_mod = reduced;
            if (base_mod == NULL) {
                bigint_free(result);
                bigint_free(exp_copy);
                bigint_free(zero);
                return NULL;
            }
        }
        bigint_shift_right_one(exp_copy);
    }

    bigint_free(zero);
    bigint_free(base_mod);
    bigint_free(exp_copy);
    return result;
}

MontgomeryCtx *montgomery_init(const BigInt *mod)
{
    MontgomeryCtx *ctx;
    BigInt *one;
    BigInt *mod_plus_one;
    BigInt *inverse_of_two;
    BigInt *radix_exponent;
    uint32_t inverse;
    unsigned iteration;

    if (!bigint_is_valid(mod) || mod->sign != 0 || bigint_is_zero(mod) ||
        (mod->digits[0] & 1u) == 0u) return NULL;
    one = bigint_from_hex("1");
    if (one == NULL || bigint_cmp_abs(mod, one) <= 0) {
        bigint_free(one);
        return NULL;
    }

    ctx = (MontgomeryCtx *)calloc(1u, sizeof(MontgomeryCtx));
    if (ctx == NULL) {
        bigint_free(one);
        return NULL;
    }
    ctx->mod = bigint_copy(mod);
    if (ctx->mod == NULL) {
        bigint_free(one);
        montgomery_free(ctx);
        return NULL;
    }
    bigint_trim(ctx->mod);
    ctx->n_words = ctx->mod->length;
    if (ctx->n_words == SIZE_MAX ||
        ctx->n_words > (size_t)(UINT64_MAX / WORD_BITS)) {
        bigint_free(one);
        montgomery_free(ctx);
        return NULL;
    }

    ctx->R = bigint_new(ctx->n_words + 1u);
    if (ctx->R == NULL) {
        bigint_free(one);
        montgomery_free(ctx);
        return NULL;
    }
    ctx->R->digits[ctx->n_words] = 1u;
    ctx->R->length = ctx->n_words + 1u;

    inverse = 1u;
    for (iteration = 0u; iteration < 5u; ++iteration) {
        inverse *= 2u - ctx->mod->digits[0] * inverse;
    }
    ctx->nprime = 0u - inverse;

    mod_plus_one = bigint_add(ctx->mod, one);
    bigint_shift_right_one(mod_plus_one);
    inverse_of_two = mod_plus_one;
    radix_exponent = bigint_from_u64((uint64_t)ctx->n_words * WORD_BITS);
    if (inverse_of_two == NULL || radix_exponent == NULL) {
        bigint_free(one);
        bigint_free(inverse_of_two);
        bigint_free(radix_exponent);
        montgomery_free(ctx);
        return NULL;
    }
    ctx->R_inv = mod_exp(inverse_of_two, radix_exponent, ctx->mod);
    bigint_free(one);
    bigint_free(inverse_of_two);
    bigint_free(radix_exponent);
    if (ctx->R_inv == NULL) {
        montgomery_free(ctx);
        return NULL;
    }
    return ctx;
}

void montgomery_free(MontgomeryCtx *ctx)
{
    if (ctx == NULL) return;
    bigint_free(ctx->mod);
    bigint_free(ctx->R);
    bigint_free(ctx->R_inv);
    free(ctx);
}

BigInt *montgomery_to_mont(const MontgomeryCtx *ctx, const BigInt *a)
{
    BigInt *reduced;
    BigInt *product;
    BigInt *result;

    if (ctx == NULL || !bigint_is_valid(a)) return NULL;
    reduced = bigint_mod_naive(a, ctx->mod);
    if (reduced == NULL) return NULL;
    product = bigint_mul_naive(reduced, ctx->R);
    bigint_free(reduced);
    if (product == NULL) return NULL;
    result = bigint_mod_naive(product, ctx->mod);
    bigint_free(product);
    return result;
}

BigInt *montgomery_from_mont(const MontgomeryCtx *ctx, const BigInt *a_bar)
{
    BigInt *one;
    BigInt *result;

    if (ctx == NULL || !bigint_is_valid(a_bar)) return NULL;
    one = bigint_from_hex("1");
    if (one == NULL) return NULL;
    result = montgomery_mul(ctx, a_bar, one);
    bigint_free(one);
    return result;
}

BigInt *montgomery_mul(const MontgomeryCtx *ctx, const BigInt *a, const BigInt *b)
{
    BigInt *left = NULL;
    BigInt *right = NULL;
    BigInt *product = NULL;
    BigInt *result = NULL;
    uint32_t *temporary = NULL;
    size_t words;
    size_t i;

    if (ctx == NULL || !bigint_is_valid(a) || !bigint_is_valid(b) ||
        ctx->n_words > (SIZE_MAX - 2u) / 2u) return NULL;
    words = ctx->n_words * 2u + 2u;
    left = bigint_mod_naive(a, ctx->mod);
    right = bigint_mod_naive(b, ctx->mod);
    if (left == NULL || right == NULL) goto cleanup;
    product = bigint_mul_naive(left, right);
    if (product == NULL) goto cleanup;
    temporary = (uint32_t *)calloc(words, sizeof(uint32_t));
    if (temporary == NULL) goto cleanup;
    if (product->length > words) goto cleanup;
    memcpy(temporary, product->digits, product->length * sizeof(uint32_t));

    for (i = 0u; i < ctx->n_words; ++i) {
        uint32_t multiplier =
            (uint32_t)((uint64_t)temporary[i] * ctx->nprime);
        uint64_t carry = 0u;
        size_t j;
        size_t k;

        for (j = 0u; j < ctx->n_words; ++j) {
            uint64_t value =
                (uint64_t)multiplier * ctx->mod->digits[j] +
                temporary[i + j] + carry;
            temporary[i + j] = (uint32_t)value;
            carry = value >> WORD_BITS;
        }
        k = i + ctx->n_words;
        while (carry != 0u) {
            uint64_t value;
            if (k >= words) goto cleanup;
            value = (uint64_t)temporary[k] + carry;
            temporary[k] = (uint32_t)value;
            carry = value >> WORD_BITS;
            ++k;
        }
    }

    result = bigint_new(ctx->n_words + 1u);
    if (result == NULL) goto cleanup;
    memcpy(result->digits, temporary + ctx->n_words,
           (ctx->n_words + 1u) * sizeof(uint32_t));
    result->length = ctx->n_words + 1u;
    bigint_trim(result);
    if (bigint_cmp_abs(result, ctx->mod) >= 0) {
        BigInt *reduced = bigint_sub(result, ctx->mod);
        bigint_free(result);
        result = reduced;
    }

cleanup:
    free(temporary);
    bigint_free(product);
    bigint_free(left);
    bigint_free(right);
    return result;
}

BigInt *montgomery_exp(const MontgomeryCtx *ctx, const BigInt *base, const BigInt *exp)
{
    BigInt *base_mont = NULL;
    BigInt *result = NULL;
    BigInt *exponent = NULL;
    BigInt *zero = NULL;
    BigInt *one = NULL;
    BigInt *ordinary = NULL;

    if (ctx == NULL || !bigint_is_valid(base) || !bigint_is_valid(exp) ||
        exp->sign != 0) return NULL;
    base_mont = montgomery_to_mont(ctx, base);
    zero = bigint_new(1u);
    exponent = bigint_copy(exp);
    one = bigint_from_hex("1");
    if (base_mont == NULL || zero == NULL || exponent == NULL || one == NULL) {
        goto cleanup;
    }
    zero->digits[0] = 0u;
    result = montgomery_to_mont(ctx, one);
    if (result == NULL) goto cleanup;

    while (bigint_cmp(exponent, zero) > 0) {
        if ((exponent->digits[0] & 1u) != 0u) {
            BigInt *next = montgomery_mul(ctx, result, base_mont);
            if (next == NULL) goto cleanup;
            bigint_free(result);
            result = next;
        }
        bigint_shift_right_one(exponent);
        if (bigint_cmp(exponent, zero) > 0) {
            BigInt *square = montgomery_mul(ctx, base_mont, base_mont);
            if (square == NULL) goto cleanup;
            bigint_free(base_mont);
            base_mont = square;
        }
    }
    ordinary = montgomery_from_mont(ctx, result);

cleanup:
    bigint_free(base_mont);
    bigint_free(result);
    bigint_free(exponent);
    bigint_free(zero);
    bigint_free(one);
    return ordinary;
}

bool bigint_equal_mod(const BigInt *a, const BigInt *b, const BigInt *m)
{
    BigInt *ra;
    BigInt *rb;
    bool result;
    if (a == NULL || b == NULL || m == NULL) return false;
    ra = bigint_mod_naive(a, m); rb = bigint_mod_naive(b, m);
    if (ra == NULL || rb == NULL) {
        bigint_free(ra); bigint_free(rb); return false;
    }
    result = bigint_cmp(ra, rb) == 0;
    bigint_free(ra); bigint_free(rb);
    return result;
}

BigInt *bigint_from_u64(uint64_t v)
{
    BigInt *res = bigint_new(2u);
    if (res == NULL) return NULL;
    res->digits[0] = (uint32_t)(v & WORD_MASK);
    res->digits[1] = (uint32_t)((v >> WORD_BITS) & WORD_MASK);
    bigint_trim(res);
    return res;
}

uint64_t bigint_to_u64_or_die(const BigInt *a)
{
    uint64_t result = 0u;
    if (!bigint_is_valid(a) || a->sign != 0 || a->length > 2u) abort();
    if (a->length > 0u) result = a->digits[0];
    if (a->length > 1u) result |= (uint64_t)a->digits[1] << WORD_BITS;
    return result;
}
