#include "bigmath.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures;

static void check(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", message);
        ++failures;
    }
}

static uint64_t reference_pow_mod(uint64_t base, uint64_t exponent,
                                  uint64_t modulus)
{
    uint64_t result = 1u % modulus;
    base %= modulus;
    while (exponent != 0u) {
        if ((exponent & 1u) != 0u) {
            result = (result * base) % modulus;
        }
        base = (base * base) % modulus;
        exponent >>= 1u;
    }
    return result;
}

static void test_parsing_and_formatting(void)
{
    BigInt *value = bigint_from_hex("0x1234567890abcdef");
    BigInt *negative = bigint_from_dec("-123456789");
    BigInt *positive = bigint_from_dec("123456789");
    BigInt *zero = bigint_from_dec("-0");
    BigInt *invalid_hex = bigint_from_hex("1g");
    BigInt *invalid_dec = bigint_from_dec("12x");
    char *text = value == NULL ? NULL : bigint_to_hex(value);

    check(value != NULL && text != NULL &&
          strcmp(text, "1234567890abcdef") == 0,
          "hex parser and formatter preserve every digit");
    check(negative != NULL && negative->sign == 1,
          "decimal parser preserves a negative sign");
    check(positive != NULL && negative != NULL &&
          bigint_cmp(negative, positive) < 0,
          "comparison orders signed operands");
    check(zero != NULL && zero->sign == 0,
          "negative zero is normalized to zero");
    check(invalid_hex == NULL && invalid_dec == NULL,
          "parsers reject invalid characters");

    free(text);
    bigint_free(value);
    bigint_free(negative);
    bigint_free(positive);
    bigint_free(zero);
    bigint_free(invalid_hex);
    bigint_free(invalid_dec);
}

static void test_modular_exponentiation(void)
{
    uint64_t modulus;
    for (modulus = 1u; modulus <= 80u; ++modulus) {
        uint64_t base;
        for (base = 0u; base <= 24u; ++base) {
            uint64_t exponent;
            for (exponent = 0u; exponent <= 16u; ++exponent) {
                BigInt *b = bigint_from_u64(base);
                BigInt *e = bigint_from_u64(exponent);
                BigInt *m = bigint_from_u64(modulus);
                BigInt *result = mod_exp(b, e, m);
                uint64_t expected = reference_pow_mod(base, exponent,
                                                       modulus);
                check(result != NULL &&
                      bigint_to_u64_or_die(result) == expected,
                      "square-and-multiply matches uint64 reference");
                bigint_free(b);
                bigint_free(e);
                bigint_free(m);
                bigint_free(result);
            }
        }
    }
}

static void test_signed_reduction(void)
{
    BigInt *value = bigint_from_dec("-123");
    BigInt *modulus = bigint_from_dec("10");
    BigInt *result = bigint_mod_naive(value, modulus);
    check(result != NULL && bigint_to_u64_or_die(result) == 7u,
          "negative values reduce to a nonnegative residue");
    bigint_free(value);
    bigint_free(modulus);
    bigint_free(result);
}

static void test_montgomery(void)
{
    uint64_t modulus;
    for (modulus = 3u; modulus <= 99u; modulus += 2u) {
        uint64_t base;
        BigInt *m = bigint_from_u64(modulus);
        MontgomeryCtx *ctx = montgomery_init(m);
        check(ctx != NULL, "Montgomery context accepts odd modulus > 1");
        for (base = 0u; base <= 15u; ++base) {
            uint64_t exponent;
            for (exponent = 0u; exponent <= 9u; ++exponent) {
                BigInt *b = bigint_from_u64(base);
                BigInt *e = bigint_from_u64(exponent);
                BigInt *ordinary = mod_exp(b, e, m);
                BigInt *fast = montgomery_exp(ctx, b, e);
                check(ordinary != NULL && fast != NULL &&
                      bigint_cmp(ordinary, fast) == 0,
                      "Montgomery exponentiation matches ordinary result");
                bigint_free(b);
                bigint_free(e);
                bigint_free(ordinary);
                bigint_free(fast);
            }
        }
        montgomery_free(ctx);
        bigint_free(m);
    }

    {
        BigInt *even = bigint_from_u64(10u);
        BigInt *one = bigint_from_u64(1u);
        check(montgomery_init(even) == NULL,
              "Montgomery context rejects even modulus");
        check(montgomery_init(one) == NULL,
              "Montgomery context rejects modulus one");
        bigint_free(even);
        bigint_free(one);
    }
}

static void test_multiword_montgomery(void)
{
    BigInt *base = bigint_from_dec("123456789012345678901234567890");
    BigInt *exponent = bigint_from_dec("123456789");
    BigInt *modulus = bigint_from_dec("4294967311");
    BigInt *ordinary = NULL;
    BigInt *encoded = NULL;
    BigInt *decoded = NULL;
    BigInt *fast = NULL;
    MontgomeryCtx *ctx = montgomery_init(modulus);

    if (ctx != NULL) {
        ordinary = mod_exp(base, exponent, modulus);
        fast = montgomery_exp(ctx, base, exponent);
        encoded = montgomery_to_mont(ctx, base);
        decoded = montgomery_from_mont(ctx, encoded);
    }
    check(ctx != NULL && ordinary != NULL && fast != NULL &&
          bigint_cmp(ordinary, fast) == 0,
          "multiword Montgomery exponentiation matches ordinary exponentiation");
    check(decoded != NULL &&
          bigint_equal_mod(base, decoded, modulus),
          "multiword Montgomery conversion round-trips modulo N");

    montgomery_free(ctx);
    bigint_free(base);
    bigint_free(exponent);
    bigint_free(modulus);
    bigint_free(ordinary);
    bigint_free(encoded);
    bigint_free(decoded);
    bigint_free(fast);
}

int main(void)
{
    test_parsing_and_formatting();
    test_modular_exponentiation();
    test_signed_reduction();
    test_montgomery();
    test_multiword_montgomery();
    if (failures != 0) {
        fprintf(stderr, "%d BigInt test(s) failed.\n", failures);
        return 1;
    }
    puts("All BigInt and Montgomery tests passed.");
    return 0;
}
