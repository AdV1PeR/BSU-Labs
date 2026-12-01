#include "rsa.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* Вспомогательные операции над BigInt                                */
/* ------------------------------------------------------------------ */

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
    size_t max_len;

    if (a == NULL || b == NULL) {
        return NULL;
    }
    max_len = (a->length > b->length) ? a->length : b->length;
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
        res->digits[i] = (uint32_t)(sum & 0xFFFFFFFFu);
        carry = sum >> 32u;
    }
    res->length = i;
    bigint_trim(res);
    return res;
}

/* Разность a - b для a >= b. */
static BigInt *bigint_sub(const BigInt *a, const BigInt *b)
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

static int bigint_is_even(const BigInt *a)
{
    return (a->digits[0] & 1u) == 0u;
}

static void bigint_shift_right_one(BigInt *a)
{
    size_t i;
    for (i = 0u; i < a->length; ++i) {
        uint32_t next = (i + 1u < a->length)
                            ? (a->digits[i + 1u] & 1u) << 31u
                            : 0u;
        a->digits[i] = (a->digits[i] >> 1u) | next;
    }
    bigint_trim(a);
}

static int bigint_is_one(const BigInt *a)
{
    return a->length == 1u && a->digits[0] == 1u;
}

static int bigint_is_zero(const BigInt *a)
{
    return a->length == 1u && a->digits[0] == 0u;
}

/* (a - b) mod m для a, b < m. */
static BigInt *bigint_sub_mod(const BigInt *a, const BigInt *b,
                              const BigInt *m)
{
    BigInt *diff;
    BigInt *sum;

    if (bigint_cmp(a, b) >= 0) {
        return bigint_sub(a, b);
    }
    sum = bigint_add(a, m);
    if (sum == NULL) {
        return NULL;
    }
    diff = bigint_sub(sum, b);
    bigint_free(sum);
    return diff;
}

/* (a * b) mod m через школьное умножение и приведение по модулю. */
static BigInt *bigint_mul_mod(const BigInt *a, const BigInt *b,
                              const BigInt *m)
{
    BigInt *product = bigint_mul_naive(a, b);
    BigInt *reduced;

    if (product == NULL) {
        return NULL;
    }
    reduced = bigint_mod_naive(product, m);
    bigint_free(product);
    return reduced;
}

/* ------------------------------------------------------------------ */
/* Расширенный алгоритм Евклида: обратный элемент по модулю          */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/* Деление с остатком и знаковые коэффициенты                         */
/* ------------------------------------------------------------------ */

static size_t bigint_bit_length(const BigInt *a)
{
    size_t bits = (a->length - 1u) * 32u;
    uint32_t top = a->digits[a->length - 1u];
    while (top != 0u) {
        ++bits;
        top >>= 1u;
    }
    return bits;
}

static void bigint_shift_left_one(BigInt *a)
{
    size_t i;
    uint32_t carry = 0u;
    for (i = 0u; i < a->length; ++i) {
        uint32_t next = a->digits[i] >> 31u;
        a->digits[i] = (a->digits[i] << 1u) | carry;
        carry = next;
    }
    if (carry != 0u) {
        BigInt *grown = bigint_new(a->length + 1u);
        if (grown == NULL) {
            return;
        }
        memcpy(grown->digits, a->digits, a->length * sizeof(uint32_t));
        grown->digits[a->length] = carry;
        free(a->digits);
        a->digits = grown->digits;
        a->length = grown->length;
        free(grown);
    }
}

static int bigint_get_bit(const BigInt *a, size_t index)
{
    size_t word = index / 32u;
    if (word >= a->length) {
        return 0;
    }
    return (int)((a->digits[word] >> (index % 32u)) & 1u);
}

static void bigint_set_bit(BigInt *a, size_t index)
{
    size_t word = index / 32u;
    if (word < a->length) {
        a->digits[word] |= 1u << (index % 32u);
    }
}

/* Деление a на b столбиком: возвращает частное, остаток — в *rem_out. */
static BigInt *bigint_divmod(const BigInt *a, const BigInt *b, BigInt **rem_out)
{
    BigInt *quotient = bigint_new(a->length);
    BigInt *remainder = bigint_from_u32(0u);
    size_t bits = bigint_bit_length(a);
    size_t i;

    if (quotient == NULL || remainder == NULL || bigint_cmp(b, remainder) == 0) {
        bigint_free(quotient);
        bigint_free(remainder);
        return NULL;
    }
    for (i = bits; i > 0u; --i) {
        BigInt *reduced;
        bigint_shift_left_one(remainder);
        if (bigint_get_bit(a, i - 1u)) {
            remainder->digits[0] |= 1u;
        }
        if (bigint_cmp(remainder, b) >= 0) {
            reduced = bigint_sub(remainder, b);
            bigint_free(remainder);
            remainder = reduced;
            if (remainder == NULL) {
                bigint_free(quotient);
                return NULL;
            }
            bigint_set_bit(quotient, i - 1u);
        }
    }
    *rem_out = remainder;
    return quotient;
}

/* Сложение знаковых чисел: знак хранится в поле sign. */
static BigInt *signed_add(const BigInt *a, const BigInt *b)
{
    BigInt *result;

    if (a->sign == b->sign) {
        result = bigint_add(a, b);
        if (result != NULL) {
            result->sign = a->sign;
        }
        return result;
    }
    {
        BigInt left = *a;
        BigInt right = *b;
        left.sign = 0;
        right.sign = 0;
        if (bigint_cmp(&left, &right) >= 0) {
            result = bigint_sub(&left, &right);
            if (result != NULL) {
                result->sign = a->sign;
            }
            return result;
        }
        result = bigint_sub(&right, &left);
    }
    if (result != NULL) {
        result->sign = b->sign;
    }
    return result;
}

static BigInt *signed_sub(const BigInt *a, const BigInt *b)
{
    BigInt *negated = bigint_copy(b);
    BigInt *result;

    if (negated == NULL) {
        return NULL;
    }
    negated->sign = negated->sign ? 0 : 1;
    result = signed_add(a, negated);
    bigint_free(negated);
    return result;
}

/*
 * Расширенный алгоритм Евклида: обратный элемент a по модулю m.
 * Коэффициенты Безу хранятся как знаковые BigInt, поэтому алгоритм
 * работает и для чётного модуля (например, функции Эйлера).
 */
static BigInt *mod_inverse(const BigInt *a, const BigInt *m)
{
    BigInt *r0 = bigint_copy(m);
    BigInt *r1 = bigint_copy(a);
    BigInt *t0 = bigint_from_u32(0u);
    BigInt *t1 = bigint_from_u32(1u);
    BigInt *result = NULL;

    if (r0 == NULL || r1 == NULL || t0 == NULL || t1 == NULL) {
        goto cleanup;
    }
    while (!bigint_is_zero(r1)) {
        BigInt *rem = NULL;
        BigInt *quotient = bigint_divmod(r0, r1, &rem);
        BigInt *product;
        BigInt *next_t;
        if (quotient == NULL) {
            goto cleanup;
        }
        product = bigint_mul_naive(quotient, t1);
        next_t = product == NULL ? NULL : signed_sub(t0, product);
        bigint_free(quotient);
        bigint_free(product);
        if (next_t == NULL) {
            bigint_free(rem);
            goto cleanup;
        }
        bigint_free(r0);
        r0 = r1;
        r1 = rem;
        bigint_free(t0);
        t0 = t1;
        t1 = next_t;
    }
    if (bigint_is_one(r0)) {
        result = bigint_mod_naive(t0, m);
    }

cleanup:
    bigint_free(r0);
    bigint_free(r1);
    bigint_free(t0);
    bigint_free(t1);
    return result;
}

/* ------------------------------------------------------------------ */
/* Проверка простоты и генерация простых чисел                        */
/* ------------------------------------------------------------------ */

/* Проверка делимости на малые простые числа перед тестом Миллера–Рабина. */
static int divisible_by_small_prime(const BigInt *n)
{
    static const uint32_t primes[] = {
        3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u, 41u, 43u,
        47u, 53u, 59u, 61u, 67u, 71u, 73u, 79u, 83u, 89u, 97u
    };
    size_t i;
    BigInt *prime;
    BigInt *remainder;
    int divisible = 0;

    for (i = 0u; i < sizeof(primes) / sizeof(primes[0]); ++i) {
        prime = bigint_from_u32(primes[i]);
        if (prime == NULL) {
            return 1;
        }
        if (bigint_cmp(n, prime) == 0) {
            /* Само число равно малому простому — оно простое. */
            bigint_free(prime);
            return 0;
        }
        remainder = bigint_mod_naive(n, prime);
        bigint_free(prime);
        if (remainder == NULL) {
            return 1;
        }
        divisible = bigint_is_zero(remainder);
        bigint_free(remainder);
        if (divisible) {
            return 1;
        }
    }
    return 0;
}

/* Тест Миллера–Рабина с заданным числом раундов. */
static int miller_rabin(const BigInt *n, unsigned rounds)
{
    BigInt *one;
    BigInt *two;
    BigInt *n_minus_one;
    BigInt *d;
    BigInt *x;
    BigInt *base;
    BigInt *three;
    unsigned s = 0u;
    unsigned round;
    int probable = 1;

    if (n == NULL) {
        return 0;
    }
    one = bigint_from_u32(1u);
    two = bigint_from_u32(2u);
    three = bigint_from_u32(3u);
    if (one == NULL || two == NULL || three == NULL ||
        bigint_cmp(n, two) < 0) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(three);
        return 0;
    }
    if (bigint_cmp(n, two) == 0 || bigint_cmp(n, three) == 0) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(three);
        return 1;
    }
    if (bigint_is_even(n)) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(three);
        return 0;
    }
    if (divisible_by_small_prime(n)) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(three);
        return 0;
    }

    n_minus_one = bigint_sub(n, one);
    d = bigint_copy(n_minus_one);
    if (n_minus_one == NULL || d == NULL) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(three);
        bigint_free(n_minus_one);
        bigint_free(d);
        return 0;
    }
    bigint_free(three);
    while (bigint_is_even(d)) {
        bigint_shift_right_one(d);
        ++s;
    }

    for (round = 0u; round < rounds && probable; ++round) {
        uint32_t value = (uint32_t)(rand() % 100000u) + 2u;
        base = bigint_from_u32(value);
        x = base == NULL ? NULL : mod_exp(base, d, n);
        bigint_free(base);
        if (x == NULL) {
            probable = 0;
            break;
        }
        if (bigint_is_one(x) || bigint_cmp(x, n_minus_one) == 0) {
            bigint_free(x);
            continue;
        }
        {
            unsigned r;
            int witness = 1;
            for (r = 1u; r < s; ++r) {
                BigInt *squared = bigint_mul_mod(x, x, n);
                bigint_free(x);
                x = squared;
                if (x == NULL) {
                    witness = 1;
                    break;
                }
                if (bigint_cmp(x, n_minus_one) == 0) {
                    witness = 0;
                    break;
                }
            }
            bigint_free(x);
            if (witness) {
                probable = 0;
            }
        }
    }

    bigint_free(one);
    bigint_free(two);
    bigint_free(n_minus_one);
    bigint_free(d);
    return probable;
}

/* Случайное число заданной битовой длины (старший бит установлен). */
static BigInt *random_bigint(size_t bits)
{
    size_t words = (bits + 31u) / 32u;
    BigInt *value = bigint_new(words);
    size_t i;

    if (value == NULL) {
        return NULL;
    }
    value->length = words;
    for (i = 0u; i < words; ++i) {
        value->digits[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();
    }
    value->digits[words - 1u] |= (1u << ((bits - 1u) % 32u));
    value->digits[0] |= 1u;
    bigint_trim(value);
    return value;
}

/* Генерация вероятно простого числа заданной битовой длины. */
static BigInt *random_prime(size_t bits)
{
    unsigned attempts = 0u;
    static int seeded = 0;

    if (!seeded) {
        srand((unsigned)time(NULL));
        seeded = 1;
    }
    while (attempts < 100000u) {
        BigInt *candidate = random_bigint(bits);
        ++attempts;
        if (candidate == NULL) {
            return NULL;
        }
        if (miller_rabin(candidate, 16u)) {
            return candidate;
        }
        bigint_free(candidate);
    }
    return NULL;
}

/* ------------------------------------------------------------------ */
/* Генерация ключей                                                   */
/* ------------------------------------------------------------------ */

static int gcd_is_one(const BigInt *a, const BigInt *b)
{
    BigInt *x = bigint_copy(a);
    BigInt *y = bigint_copy(b);
    BigInt *one = bigint_from_u32(1u);
    int result = 0;

    if (x == NULL || y == NULL || one == NULL) {
        goto cleanup;
    }
    while (!bigint_is_zero(y)) {
        BigInt *r = bigint_mod_naive(x, y);
        bigint_free(x);
        x = y;
        y = r;
        if (y == NULL) {
            goto cleanup;
        }
    }
    result = bigint_is_one(x);

cleanup:
    bigint_free(x);
    bigint_free(y);
    bigint_free(one);
    return result;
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
    BigInt *p_minus_one = NULL;
    BigInt *q_minus_one = NULL;
    size_t p_bits;
    size_t q_bits;

    if (pub_out == NULL || priv_out == NULL) {
        return -1;
    }
    *pub_out = NULL;
    *priv_out = NULL;
    if (bits < 32u || bits > 2048u) {
        return -1;
    }
    if (e_value == 0u) {
        e_value = RSA_DEFAULT_E;
    }
    if (e_value < 3u || (e_value & 1u) == 0u) {
        return -1;
    }

    p_bits = bits / 2u;
    q_bits = bits - p_bits;
    one = bigint_from_u32(1u);
    e = bigint_from_u32(e_value);
    p = random_prime(p_bits);
    q = random_prime(q_bits);
    if (one == NULL || e == NULL || p == NULL || q == NULL ||
        bigint_cmp(p, q) == 0) {
        goto failure;
    }

    n = bigint_mul_naive(p, q);
    p_minus_one = bigint_sub(p, one);
    q_minus_one = bigint_sub(q, one);
    phi = (p_minus_one == NULL || q_minus_one == NULL)
              ? NULL
              : bigint_mul_naive(p_minus_one, q_minus_one);
    if (n == NULL || phi == NULL || !gcd_is_one(e, phi)) {
        goto failure;
    }
    d = mod_inverse(e, phi);
    if (d == NULL) {
        goto failure;
    }

    pub = (RSA_PublicKey *)calloc(1u, sizeof(RSA_PublicKey));
    priv = (RSA_PrivateKey *)calloc(1u, sizeof(RSA_PrivateKey));
    if (pub == NULL || priv == NULL) {
        goto failure;
    }

    pub->n = n;
    pub->e = e;
    pub->bitlen = bits;
    n = NULL;
    e = NULL;

    priv->n = bigint_copy(pub->n);
    priv->d = d;
    priv->p = p;
    priv->q = q;
    priv->bitlen = bits;
    d = NULL;
    p = NULL;
    q = NULL;
    if (priv->n == NULL) {
        goto failure;
    }

    /* Предвычисления для китайской теоремы об остатках. */
    priv->dp = bigint_mod_naive(priv->d, p_minus_one);
    priv->dq = bigint_mod_naive(priv->d, q_minus_one);
    priv->qinv = mod_inverse(priv->q, priv->p);
    if (priv->dp == NULL || priv->dq == NULL || priv->qinv == NULL) {
        goto failure;
    }

    bigint_free(one);
    bigint_free(p_minus_one);
    bigint_free(q_minus_one);
    bigint_free(phi);
    *pub_out = pub;
    *priv_out = priv;
    return 0;

failure:
    bigint_free(one);
    bigint_free(p);
    bigint_free(q);
    bigint_free(n);
    bigint_free(phi);
    bigint_free(e);
    bigint_free(d);
    bigint_free(p_minus_one);
    bigint_free(q_minus_one);
    if (pub != NULL) {
        rsa_free_public(pub);
    }
    if (priv != NULL) {
        rsa_free_private(priv);
    }
    return -1;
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

/* ------------------------------------------------------------------ */
/* Шифрование и дешифрование                                          */
/* ------------------------------------------------------------------ */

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
    BigInt *m1;
    BigInt *m2;
    BigInt *h;
    BigInt *diff;
    BigInt *product;
    BigInt *result;

    if (c == NULL || priv == NULL || priv->n == NULL || priv->d == NULL ||
        bigint_cmp(c, priv->n) >= 0) {
        return NULL;
    }
    if (priv->p == NULL || priv->q == NULL || priv->dp == NULL ||
        priv->dq == NULL || priv->qinv == NULL) {
        return mod_exp(c, priv->d, priv->n);
    }

    m1 = mod_exp(c, priv->dp, priv->p);
    m2 = mod_exp(c, priv->dq, priv->q);
    if (m1 == NULL || m2 == NULL) {
        bigint_free(m1);
        bigint_free(m2);
        return NULL;
    }
    diff = bigint_sub_mod(m1, m2, priv->p);
    h = diff == NULL ? NULL : bigint_mul_mod(priv->qinv, diff, priv->p);
    product = h == NULL ? NULL : bigint_mul_naive(h, priv->q);
    result = product == NULL ? NULL : bigint_add(m2, product);

    bigint_free(m1);
    bigint_free(m2);
    bigint_free(diff);
    bigint_free(h);
    bigint_free(product);
    if (result != NULL && bigint_cmp(result, priv->n) >= 0) {
        BigInt *reduced = bigint_mod_naive(result, priv->n);
        bigint_free(result);
        result = reduced;
    }
    return result;
}

/* ------------------------------------------------------------------ */
/* Преобразование строка <-> число                                    */
/* ------------------------------------------------------------------ */

BigInt *rsa_str_to_number(const uint8_t *str, size_t len)
{
    BigInt *res = bigint_new(1u);
    BigInt *base = bigint_from_u32(256u);
    size_t i;

    if (str == NULL || res == NULL || base == NULL) {
        bigint_free(res);
        bigint_free(base);
        return NULL;
    }
    for (i = 0u; i < len; ++i) {
        BigInt *mul = bigint_mul_naive(res, base);
        BigInt *byte_val = bigint_from_u32((uint32_t)str[i]);
        BigInt *sum = (mul == NULL || byte_val == NULL)
                          ? NULL
                          : bigint_add(mul, byte_val);
        bigint_free(mul);
        bigint_free(byte_val);
        bigint_free(res);
        res = sum;
        if (res == NULL) {
            break;
        }
    }
    bigint_free(base);
    return res;
}

uint8_t *rsa_number_to_str(const BigInt *m, size_t *out_len)
{
    char *hex;
    size_t hex_len;
    uint8_t *out;
    size_t i;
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
        uint8_t hi = (uint8_t)((hex[i] >= 'a') ? (hex[i] - 'a' + 10u)
                                               : ((hex[i] >= 'A')
                                                      ? (hex[i] - 'A' + 10u)
                                                      : (hex[i] - '0')));
        uint8_t lo = (uint8_t)((hex[i + 1u] >= 'a')
                                   ? (hex[i + 1u] - 'a' + 10u)
                                   : ((hex[i + 1u] >= 'A')
                                          ? (hex[i + 1u] - 'A' + 10u)
                                          : (hex[i + 1u] - '0')));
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
    bool ok;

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
