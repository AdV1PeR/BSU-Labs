#include "bigmath.h"

#include <stdio.h>
#include <stdlib.h>

static int print_value(const char *label, const BigInt *value)
{
    char *text = bigint_to_hex(value);
    if (text == NULL) {
        fprintf(stderr, "Failed to format %s.\n", label);
        return 0;
    }
    if (printf("%s%s\n", label, text) < 0) {
        fprintf(stderr, "Failed to print %s.\n", label);
        free(text);
        return 0;
    }
    free(text);
    return 1;
}

int main(void)
{
    BigInt *base = bigint_from_dec("12345678901234567890");
    BigInt *exponent = bigint_from_dec("12345");
    BigInt *modulus = bigint_from_dec("1000000007");
    BigInt *ordinary = NULL;
    BigInt *montgomery = NULL;
    MontgomeryCtx *ctx = NULL;
    int status = 1;

    if (base == NULL || exponent == NULL || modulus == NULL) {
        fprintf(stderr, "Failed to initialize the demonstration values.\n");
        goto cleanup;
    }

    ordinary = mod_exp(base, exponent, modulus);
    ctx = montgomery_init(modulus);
    if (ctx != NULL) {
        montgomery = montgomery_exp(ctx, base, exponent);
    }
    if (ordinary == NULL || montgomery == NULL) {
        fprintf(stderr, "Modular exponentiation failed.\n");
        goto cleanup;
    }

    if (!print_value("base (hex)       = ", base) ||
        !print_value("exponent (hex)   = ", exponent) ||
        !print_value("modulus (hex)    = ", modulus) ||
        !print_value("square/mul (hex) = ", ordinary) ||
        !print_value("Montgomery (hex) = ", montgomery)) {
        goto cleanup;
    }
    if (bigint_cmp(ordinary, montgomery) != 0) {
        fprintf(stderr, "The modular exponentiation results do not match.\n");
        goto cleanup;
    }

    if (puts("Results match.") == EOF) {
        fprintf(stderr, "Failed to print the result status.\n");
        goto cleanup;
    }
    status = 0;

cleanup:
    bigint_free(base);
    bigint_free(exponent);
    bigint_free(modulus);
    bigint_free(ordinary);
    bigint_free(montgomery);
    montgomery_free(ctx);
    return status;
}
