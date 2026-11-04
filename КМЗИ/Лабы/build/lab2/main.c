#include "bigmath.h"

#include <stdio.h>
#include <stdlib.h>

int main(void) {
    BigInt *a = bigint_from_hex("1234");
    BigInt *b = bigint_from_hex("5678");
    BigInt *mod = bigint_from_hex("1000003");
    BigInt *pow = mod_exp(a, b, mod);
    char *a_hex = bigint_to_hex(a);
    char *b_hex = bigint_to_hex(b);
    char *mod_hex = bigint_to_hex(mod);
    char *pow_hex = bigint_to_hex(pow);

    printf("a = %s\n", a_hex);
    printf("b = %s\n", b_hex);
    printf("mod = %s\n", mod_hex);
    printf("pow = %s\n", pow_hex);

    free(a_hex); free(b_hex); free(mod_hex); free(pow_hex);
    bigint_free(a); bigint_free(b); bigint_free(mod); bigint_free(pow);
    return 0;
}
