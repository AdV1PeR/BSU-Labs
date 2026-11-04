#include "belt.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void print_hex(const uint8_t *data, size_t len)
{
    size_t i;
    for (i = 0; i < len; ++i) {
        printf("%02x", data[i]);
    }
    printf("\n");
}

int main(void)
{
    const char *msg = "Hello BELT world!";
    const uint8_t key[BELT_KEY_SIZE] = {
        0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07,
        0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e, 0x0f,
        0x10, 0x11, 0x12, 0x13, 0x14, 0x15, 0x16, 0x17,
        0x18, 0x19, 0x1a, 0x1b, 0x1c, 0x1d, 0x1e, 0x1f
    };
    const uint8_t iv[BELT_BLOCK_SIZE] = {
        0x10, 0x20, 0x30, 0x40, 0x50, 0x60, 0x70, 0x80,
        0x90, 0xa0, 0xb0, 0xc0, 0xd0, 0xe0, 0xf0, 0x00
    };
    uint8_t encrypted_ecb[256] = {0};
    uint8_t decrypted_ecb[256] = {0};
    uint8_t encrypted_cbc[256] = {0};
    uint8_t decrypted_cbc[256] = {0};
    uint8_t mac[BELT_MAC_SIZE] = {0};
    size_t message_len = strlen(msg);
    size_t ecb_cipher_len = 0u;
    size_t ecb_plain_len = 0u;
    size_t cbc_cipher_len = 0u;
    size_t cbc_plain_len = 0u;
    int rc;

    rc = belt_encrypt_ecb((const uint8_t *)msg, message_len, key,
                          encrypted_ecb, &ecb_cipher_len);
    if (rc != 0) {
        fputs("ECB encrypt failed\n", stderr);
        return 1;
    }
    printf("ECB ciphertext: ");
    print_hex(encrypted_ecb, ecb_cipher_len);
    rc = belt_decrypt_ecb(encrypted_ecb, ecb_cipher_len, key,
                          decrypted_ecb, &ecb_plain_len);
    if (rc != 0 || ecb_plain_len != message_len ||
        memcmp(decrypted_ecb, msg, message_len) != 0) {
        fputs("ECB round-trip verification failed\n", stderr);
        return 1;
    }
    printf("ECB round-trip: %.*s (%zu bytes)\n",
           (int)ecb_plain_len, decrypted_ecb, ecb_plain_len);

    rc = belt_encrypt_cbc((const uint8_t *)msg, message_len, key, iv,
                          encrypted_cbc, &cbc_cipher_len);
    if (rc != 0) {
        fputs("CBC encrypt failed\n", stderr);
        return 1;
    }
    printf("CBC ciphertext: ");
    print_hex(encrypted_cbc, cbc_cipher_len);
    rc = belt_decrypt_cbc(encrypted_cbc, cbc_cipher_len, key, iv,
                          decrypted_cbc, &cbc_plain_len);
    if (rc != 0 || cbc_plain_len != message_len ||
        memcmp(decrypted_cbc, msg, message_len) != 0) {
        fputs("CBC round-trip verification failed\n", stderr);
        return 1;
    }
    printf("CBC round-trip: %.*s (%zu bytes)\n",
           (int)cbc_plain_len, decrypted_cbc, cbc_plain_len);

    rc = belt_mac((const uint8_t *)msg, message_len, key, mac);
    if (rc != 0) {
        fputs("MAC failed\n", stderr);
        return 1;
    }
    printf("MAC: ");
    print_hex(mac, BELT_MAC_SIZE);

    return 0;
}
