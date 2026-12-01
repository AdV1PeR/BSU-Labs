#include "rsa.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Печать длинного числа в шестнадцатеричном виде. */
static void print_big(const char *label, const BigInt *value)
{
    char *hex;
    if (value == NULL) {
        printf("%s<none>\n", label);
        return;
    }
    hex = bigint_to_hex(value);
    if (hex == NULL) {
        printf("%s<format error>\n", label);
        return;
    }
    printf("%s%s\n", label, hex);
    free(hex);
}

int main(void)
{
    RSA_PublicKey *pub = NULL;
    RSA_PrivateKey *priv = NULL;
    const uint8_t msg[] = "A";
    size_t message_len = sizeof(msg) - 1u;
    size_t decoded_len = 0u;
    uint8_t *decoded = NULL;
    BigInt *m = rsa_str_to_number(msg, message_len);
    BigInt *c = NULL;
    BigInt *d = NULL;
    char *m_hex = NULL;
    char *c_hex = NULL;
    char *d_hex = NULL;
    int rc = 1;

    if (m == NULL) {
        fprintf(stderr, "message conversion failed\n");
        goto cleanup;
    }
    if (rsa_generate_keys(&pub, &priv, 12u, RSA_DEFAULT_E) != 0) {
        fprintf(stderr, "keygen failed\n");
        goto cleanup;
    }
    c = rsa_encrypt(m, pub);
    if (c == NULL) {
        fprintf(stderr, "encryption failed (message may be outside the toy modulus)\n");
        goto cleanup;
    }
    d = rsa_decrypt(c, priv);
    if (d == NULL) {
        fprintf(stderr, "decryption failed\n");
        goto cleanup;
    }
    decoded = rsa_number_to_str(d, &decoded_len);
    if (decoded == NULL || decoded_len != message_len ||
        memcmp(decoded, msg, message_len) != 0) {
        fprintf(stderr, "RSA round-trip verification failed\n");
        goto cleanup;
    }
    if (!rsa_check_keypair(pub, priv)) {
        fprintf(stderr, "RSA key-pair consistency check failed\n");
        goto cleanup;
    }

    printf("Параметры ключа (учебный размер 12 бит):\n");
    print_big("  p = ", priv->p);
    print_big("  q = ", priv->q);
    print_big("  n = ", pub->n);
    print_big("  e = ", pub->e);
    print_big("  d = ", priv->d);
    printf("\nШифрование сообщения \"%.*s\":\n", (int)message_len, msg);
    print_big("  m = ", m);
    print_big("  c = ", c);
    print_big("  m' = ", d);

    m_hex = bigint_to_hex(m);
    c_hex = bigint_to_hex(c);
    d_hex = bigint_to_hex(d);
    if (m_hex == NULL || c_hex == NULL || d_hex == NULL) {
        fprintf(stderr, "hex formatting failed\n");
        goto cleanup;
    }
    printf("\nrecovered text: %.*s\n", (int)decoded_len, decoded);
    puts("round-trip valid = yes");
    rc = 0;

cleanup:
    free(m_hex);
    free(c_hex);
    free(d_hex);
    free(decoded);
    bigint_free(m); bigint_free(c); bigint_free(d);
    rsa_free_public(pub); rsa_free_private(priv);
    return rc;
}
