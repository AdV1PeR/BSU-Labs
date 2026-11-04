#include "rsa.h"

#include <stdio.h>
#include <string.h>

int main(void)
{
    const unsigned char msg[] = "hello";
    BigInt *m = rsa_str_to_number(msg, strlen((const char *)msg));
    BigInt *e = bigint_from_hex("10001");
    BigInt *n = bigint_from_hex("65537");
    BigInt *c = NULL;
    BigInt *d = NULL;
    char *m_hex;
    char *c_hex;

    if (m == NULL || e == NULL || n == NULL) return 1;
    c = mod_exp(m, e, n);
    d = mod_exp(c, e, n);
    if (c == NULL || d == NULL) return 1;
    m_hex = bigint_to_hex(m);
    c_hex = bigint_to_hex(c);
    printf("m=%s\n", m_hex != NULL ? m_hex : "null");
    printf("c=%s\n", c_hex != NULL ? c_hex : "null");
    printf("d=%s\n", bigint_to_hex(d));
    free(m_hex); free(c_hex);
    bigint_free(m); bigint_free(e); bigint_free(n); bigint_free(c); bigint_free(d);
    return 0;
}
