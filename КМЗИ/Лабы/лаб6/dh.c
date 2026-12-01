#include "dh.h"
#include "sha256.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* Служебные операции над BigInt                                      */
/* ------------------------------------------------------------------ */

static int bn_is_zero(const BigInt *a)
{
    size_t i;
    for (i = 0u; i < a->length; ++i) {
        if (a->digits[i] != 0u) {
            return 0;
        }
    }
    return 1;
}

static int bn_is_one(const BigInt *a)
{
    return a->length == 1u && a->digits[0] == 1u;
}

static int bn_is_even(const BigInt *a)
{
    return (a->digits[0] & 1u) == 0u;
}

/* Сдвиг вправо на один бит на месте. */
static void bn_shr1(BigInt *a)
{
    size_t i;
    for (i = 0u; i < a->length; ++i) {
        uint32_t next = (i + 1u < a->length)
                            ? (a->digits[i + 1u] & 1u) << 31u
                            : 0u;
        a->digits[i] = (a->digits[i] >> 1u) | next;
    }
    while (a->length > 1u && a->digits[a->length - 1u] == 0u) {
        a->length--;
    }
}

/* Сдвиг влево на один бит на месте. */
static int bn_shl1(BigInt *a)
{
    size_t i;
    uint32_t carry = 0u;
    for (i = 0u; i < a->length; ++i) {
        uint32_t next = a->digits[i] >> 31u;
        a->digits[i] = (a->digits[i] << 1u) | carry;
        carry = next;
    }
    if (carry != 0u) {
        uint32_t *grown = (uint32_t *)realloc(
            a->digits, (a->length + 1u) * sizeof(uint32_t));
        if (grown == NULL) {
            return -1;
        }
        a->digits = grown;
        a->digits[a->length] = carry;
        a->length++;
    }
    return 0;
}

/* a - v для a >= v. */
static BigInt *bn_sub_u32(const BigInt *a, uint32_t v)
{
    BigInt *res = bigint_copy(a);
    uint64_t borrow = v;
    size_t i;

    if (res == NULL) {
        return NULL;
    }
    for (i = 0u; i < res->length && borrow != 0u; ++i) {
        uint64_t cur = res->digits[i];
        if (cur < borrow) {
            res->digits[i] = (uint32_t)(cur + (1ULL << 32u) - borrow);
            borrow = 1u;
        } else {
            res->digits[i] = (uint32_t)(cur - borrow);
            borrow = 0u;
        }
    }
    while (res->length > 1u && res->digits[res->length - 1u] == 0u) {
        res->length--;
    }
    return res;
}

/* q = (p - 1) / 2 для нечётного p. */
static BigInt *bn_half_minus_one(const BigInt *p)
{
    BigInt *one = bigint_from_u64(1u);
    BigInt *q = NULL;
    BigInt *pm1 = NULL;

    if (one == NULL) {
        return NULL;
    }
    pm1 = bn_sub_u32(p, 1u);
    bigint_free(one);
    if (pm1 == NULL) {
        return NULL;
    }
    q = bigint_copy(pm1);
    bigint_free(pm1);
    if (q == NULL) {
        return NULL;
    }
    bn_shr1(q);
    return q;
}

/* ------------------------------------------------------------------ */
/* Проверка простоты и генерация параметров                           */
/* ------------------------------------------------------------------ */

static int divisible_by_small_prime(const BigInt *n)
{
    static const uint32_t primes[] = {
        3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u, 41u, 43u,
        47u, 53u, 59u, 61u, 67u, 71u, 73u, 79u, 83u, 89u, 97u
    };
    size_t i;

    for (i = 0u; i < sizeof(primes) / sizeof(primes[0]); ++i) {
        BigInt *prime = bigint_from_u64(primes[i]);
        BigInt *rem;
        int equal;
        if (prime == NULL) {
            return 1;
        }
        equal = bigint_cmp(n, prime) == 0;
        rem = equal ? NULL : bigint_mod_naive(n, prime);
        bigint_free(prime);
        if (equal) {
            return 0;
        }
        if (rem == NULL) {
            return 1;
        }
        if (bn_is_zero(rem)) {
            bigint_free(rem);
            return 1;
        }
        bigint_free(rem);
    }
    return 0;
}

/* Тест Миллера–Рабина: 1 — вероятно простое, 0 — составное. */
static BigInt *random_bigint(size_t bits);

static int miller_rabin(const BigInt *n, unsigned rounds)
{
    BigInt *one = NULL;
    BigInt *two = NULL;
    BigInt *three = NULL;
    BigInt *n_minus_one = NULL;
    BigInt *d = NULL;
    BigInt *x = NULL;
    BigInt *base = NULL;
    unsigned s = 0u;
    unsigned round;
    int probable = 1;

    if (n == NULL) {
        return 0;
    }
    one = bigint_from_u64(1u);
    two = bigint_from_u64(2u);
    three = bigint_from_u64(3u);
    if (one == NULL || two == NULL || three == NULL ||
        bigint_cmp(n, two) < 0) {
        goto cleanup;
    }
    if (bigint_cmp(n, two) == 0 || bigint_cmp(n, three) == 0) {
        bigint_free(one); bigint_free(two); bigint_free(three);
        return 1;
    }
    if (bn_is_even(n) || divisible_by_small_prime(n)) {
        bigint_free(one); bigint_free(two); bigint_free(three);
        return 0;
    }

    n_minus_one = bn_sub_u32(n, 1u);
    d = n_minus_one == NULL ? NULL : bigint_copy(n_minus_one);
    if (n_minus_one == NULL || d == NULL) {
        goto cleanup;
    }
    while (bn_is_even(d)) {
        bn_shr1(d);
        ++s;
    }

    for (round = 0u; round < rounds && probable; ++round) {
        BigInt *modulus = bn_sub_u32(n, 1u);
        BigInt *reduced;
        unsigned r;
        int witness = 1;

        if (modulus == NULL) {
            probable = 0;
            break;
        }
        {
            /* случайное основание: (rand mod (n-1)) + 1 */
            BigInt *raw = NULL;
            size_t words = n->length;
            raw = bigint_new(words == 0u ? 1u : words);
            if (raw == NULL) {
                bigint_free(modulus);
                probable = 0;
                break;
            }
            {
                size_t i;
                for (i = 0u; i < words; ++i) {
                    raw->digits[i] = ((uint32_t)rand() << 16) ^
                                     (uint32_t)rand();
                }
            }
            while (raw->length > 1u && raw->digits[raw->length - 1u] == 0u) {
                raw->length--;
            }
            reduced = bigint_mod_naive(raw, modulus);
            bigint_free(raw);
        }
        bigint_free(modulus);
        if (reduced == NULL) {
            probable = 0;
            break;
        }
        if (bigint_cmp(reduced, two) < 0) {
            bigint_free(reduced);
            reduced = bigint_copy(two);
            if (reduced == NULL) {
                probable = 0;
                break;
            }
        }
        base = reduced;
        x = mod_exp(base, d, n);
        bigint_free(base);
        base = NULL;
        if (x == NULL) {
            probable = 0;
            break;
        }
        if (bn_is_one(x) || bigint_cmp(x, n_minus_one) == 0) {
            bigint_free(x);
            x = NULL;
            continue;
        }
        for (r = 1u; r < s; ++r) {
            BigInt *squared = bigint_mul_naive(x, x);
            BigInt *reduced_sq;
            bigint_free(x);
            x = NULL;
            if (squared == NULL) {
                witness = 1;
                break;
            }
            reduced_sq = bigint_mod_naive(squared, n);
            bigint_free(squared);
            x = reduced_sq;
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
        x = NULL;
        if (witness) {
            probable = 0;
        }
    }

cleanup:
    bigint_free(one);
    bigint_free(two);
    bigint_free(three);
    bigint_free(n_minus_one);
    bigint_free(d);
    bigint_free(x);
    bigint_free(base);
    return probable;
}

/* Случайное нечётное число заданной длины со старшим битом. */
static BigInt *random_bigint(size_t bits)
{
    size_t words = (bits + 31u) / 32u;
    BigInt *value = bigint_new(words);
    size_t i;

    if (value == NULL || words == 0u) {
        bigint_free(value);
        return NULL;
    }
    value->length = words;
    for (i = 0u; i < words; ++i) {
        value->digits[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();
    }
    if (bits % 32u != 0u) {
        value->digits[words - 1u] &= ((uint32_t)1u << (bits % 32u)) - 1u;
    }
    value->digits[words - 1u] |= (uint32_t)1u << ((bits - 1u) % 32u);
    value->digits[0] |= 1u;
    return value;
}

static void ensure_seeded(void)
{
    static int seeded = 0;
    if (!seeded) {
        srand((unsigned)time(NULL));
        seeded = 1;
    }
}

/* Безопасное простое p = 2q + 1 длины bits. */
static BigInt *random_safe_prime(size_t bits)
{
    unsigned attempts;

    ensure_seeded();
    for (attempts = 0u; attempts < 200000u; ++attempts) {
        BigInt *q = random_bigint(bits - 1u);
        BigInt *p;
        if (q == NULL) {
            return NULL;
        }
        if (!miller_rabin(q, 12u)) {
            bigint_free(q);
            continue;
        }
        p = bigint_copy(q);
        if (p == NULL || bn_shl1(p) != 0) {
            bigint_free(q);
            bigint_free(p);
            return NULL;
        }
        p->digits[0] |= 1u;
        if (miller_rabin(p, 12u)) {
            bigint_free(q);
            return p;
        }
        bigint_free(q);
        bigint_free(p);
    }
    return NULL;
}

/* Генератор подгруппы простого порядка q для p = 2q + 1.
 *
 * Если взять произвольный первообразный корень h по модулю p, то
 * g = h^2 mod p имеет порядок q: g^q = h^(2q) = h^(p-1) = 1, а g != 1.
 * Поэтому public-значения всегда лежат в подгруппе квадратичных вычетов,
 * что упрощает проверку и защищает от попадания в малую подгруппу {1, p-1}.
 */
static BigInt *find_generator(const BigInt *p, const BigInt *q)
{
    BigInt *two = bigint_from_u64(2u);
    BigInt *one = bigint_from_u64(1u);
    BigInt *g = NULL;
    uint64_t candidate;

    if (two == NULL || one == NULL) {
        bigint_free(two);
        bigint_free(one);
        return NULL;
    }
    for (candidate = 2u; candidate < 1000u; ++candidate) {
        BigInt *h = bigint_from_u64(candidate);
        BigInt *pow2;

        if (h == NULL) {
            break;
        }
        pow2 = mod_exp(h, two, p);
        bigint_free(h);
        if (pow2 == NULL) {
            break;
        }
        if (!bn_is_one(pow2)) {
            BigInt *check = mod_exp(pow2, q, p);
            int ok = check != NULL && bn_is_one(check);
            bigint_free(check);
            if (ok) {
                g = pow2;
                break;
            }
        }
        bigint_free(pow2);
    }
    bigint_free(two);
    bigint_free(one);
    return g;
}

int dh_generate_prime(DH_Params **params_out, size_t bits, bool safe_prime)
{
    DH_Params *params;
    BigInt *p;

    (void)safe_prime;
    if (params_out == NULL || bits < 32u || bits > 512u) {
        return -1;
    }
    *params_out = NULL;
    params = (DH_Params *)calloc(1u, sizeof(DH_Params));
    if (params == NULL) {
        return -1;
    }
    p = random_safe_prime(bits);
    if (p == NULL) {
        free(params);
        return -1;
    }
    params->p = p;
    params->q = bn_half_minus_one(p);
    params->g = params->q == NULL ? NULL : find_generator(p, params->q);
    params->bitlen = bits;
    if (params->q == NULL || params->g == NULL) {
        dh_params_free(params);
        return -1;
    }
    *params_out = params;
    return 0;
}

/* ------------------------------------------------------------------ */
/* Ключи и общий секрет                                               */
/* ------------------------------------------------------------------ */

DH_PrivateKey *dh_generate_private_key(const DH_Params *params)
{
    DH_PrivateKey *priv;
    BigInt *two;
    unsigned attempts;

    if (params == NULL || params->p == NULL || params->q == NULL) {
        return NULL;
    }
    priv = (DH_PrivateKey *)calloc(1u, sizeof(DH_PrivateKey));
    two = bigint_from_u64(2u);
    if (priv == NULL || two == NULL) {
        bigint_free(two);
        free(priv);
        return NULL;
    }
    ensure_seeded();
    for (attempts = 0u; attempts < 1000u; ++attempts) {
        BigInt *raw = random_bigint(params->bitlen);
        if (raw == NULL) {
            break;
        }
        if (bigint_cmp(raw, two) >= 0) {
            priv->x = bigint_mod_naive(raw, params->q);
            bigint_free(raw);
            if (priv->x != NULL &&
                bigint_cmp(priv->x, two) >= 0 &&
                bigint_cmp(priv->x, params->q) < 0) {
                break;
            }
            bigint_free(priv->x);
            priv->x = NULL;
        } else {
            bigint_free(raw);
        }
    }
    bigint_free(two);
    if (priv->x == NULL) {
        free(priv);
        return NULL;
    }
    priv->bitlen = params->bitlen;
    return priv;
}

DH_PublicKey *dh_compute_public_key(const DH_Params *params,
                                    const DH_PrivateKey *priv)
{
    DH_PublicKey *pub;
    BigInt *two;

    if (params == NULL || priv == NULL || params->p == NULL ||
        params->g == NULL || params->q == NULL || priv->x == NULL) {
        return NULL;
    }
    two = bigint_from_u64(2u);
    if (two == NULL) {
        return NULL;
    }
    if (bigint_cmp(priv->x, two) < 0 ||
        bigint_cmp(priv->x, params->q) >= 0) {
        bigint_free(two);
        return NULL;
    }
    bigint_free(two);
    pub = (DH_PublicKey *)calloc(1u, sizeof(DH_PublicKey));
    if (pub == NULL) {
        return NULL;
    }
    pub->Y = mod_exp(params->g, priv->x, params->p);
    if (pub->Y == NULL) {
        free(pub);
        return NULL;
    }
    return pub;
}

BigInt *dh_compute_shared_secret(const DH_Params *params,
                                 const DH_PrivateKey *priv,
                                 const DH_PublicKey *other_pub)
{
    BigInt *one;
    BigInt *two;
    BigInt *p_minus_one;
    BigInt *check;

    if (params == NULL || priv == NULL || other_pub == NULL ||
        params->p == NULL || params->q == NULL ||
        priv->x == NULL || other_pub->Y == NULL) {
        return NULL;
    }
    one = bigint_from_u64(1u);
    two = bigint_from_u64(2u);
    p_minus_one = bn_sub_u32(params->p, 1u);
    if (one == NULL || two == NULL || p_minus_one == NULL) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(p_minus_one);
        return NULL;
    }
    if (bigint_cmp(priv->x, two) < 0 ||
        bigint_cmp(priv->x, params->q) >= 0 ||
        bigint_cmp(other_pub->Y, one) <= 0 ||
        bigint_cmp(other_pub->Y, p_minus_one) >= 0) {
        bigint_free(one);
        bigint_free(two);
        bigint_free(p_minus_one);
        return NULL;
    }
    /* Публичное значение должно лежать в подгруппе порядка q. */
    check = mod_exp(other_pub->Y, params->q, params->p);
    bigint_free(one);
    bigint_free(two);
    bigint_free(p_minus_one);
    if (check == NULL || !bn_is_one(check)) {
        bigint_free(check);
        return NULL;
    }
    bigint_free(check);
    return mod_exp(other_pub->Y, priv->x, params->p);
}

/* ------------------------------------------------------------------ */
/* KDF и преобразование в байты                                       */
/* ------------------------------------------------------------------ */

uint8_t *dh_shared_secret_to_bytes(const BigInt *s, size_t *out_len)
{
    char *hex;
    size_t hex_len;
    uint8_t *bytes;
    size_t i;
    size_t pos = 0u;

    if (s == NULL || out_len == NULL) {
        return NULL;
    }
    hex = bigint_to_hex(s);
    if (hex == NULL) {
        return NULL;
    }
    hex_len = strlen(hex);
    if (hex_len == 0u) {
        free(hex);
        *out_len = 0u;
        return (uint8_t *)calloc(1u, sizeof(uint8_t));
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
    bytes = (uint8_t *)calloc(hex_len / 2u + 1u, sizeof(uint8_t));
    if (bytes == NULL) {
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
        bytes[pos++] = (uint8_t)((hi << 4u) | lo);
    }
    free(hex);
    *out_len = pos;
    return bytes;
}

int dh_derive_key(const BigInt *s, uint8_t *out, size_t out_len)
{
    uint8_t *bytes;
    size_t len = 0u;
    size_t produced = 0u;
    uint32_t counter = 0u;
    uint8_t *input = NULL;

    if (s == NULL || out == NULL || out_len == 0u) {
        return -1;
    }
    bytes = dh_shared_secret_to_bytes(s, &len);
    if (bytes == NULL) {
        return -1;
    }
    if (len == 0u) {
        free(bytes);
        return -1;
    }
    input = (uint8_t *)malloc(len + 4u);
    if (input == NULL) {
        free(bytes);
        return -1;
    }
    memcpy(input, bytes, len);
    free(bytes);
    while (produced < out_len) {
        uint8_t block[SHA256_HASH_SIZE];
        size_t take;
        input[len] = (uint8_t)(counter >> 24u);
        input[len + 1u] = (uint8_t)(counter >> 16u);
        input[len + 2u] = (uint8_t)(counter >> 8u);
        input[len + 3u] = (uint8_t)counter;
        sha256_compute(input, len + 4u, block);
        take = out_len - produced;
        if (take > sizeof(block)) {
            take = sizeof(block);
        }
        memcpy(out + produced, block, take);
        produced += take;
        counter++;
    }
    free(input);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Освобождение                                                       */
/* ------------------------------------------------------------------ */

void dh_params_free(DH_Params *params)
{
    if (params == NULL) {
        return;
    }
    bigint_free(params->p);
    bigint_free(params->g);
    bigint_free(params->q);
    free(params);
}

void dh_private_free(DH_PrivateKey *priv)
{
    if (priv == NULL) {
        return;
    }
    bigint_free(priv->x);
    free(priv);
}

void dh_public_free(DH_PublicKey *pub)
{
    if (pub == NULL) {
        return;
    }
    bigint_free(pub->Y);
    free(pub);
}
