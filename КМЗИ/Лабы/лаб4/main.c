#include "sha256.h"

#include <stdio.h>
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
    const char *msg = "hello world";
    uint8_t hash[SHA256_HASH_SIZE];
    char hex[SHA256_HASH_SIZE * 2 + 1];
    int rc;

    sha256_compute((const uint8_t *)msg, strlen(msg), hash);
    rc = sha256_hash_to_hex(hash, hex, sizeof(hex));
    if (rc != 0) {
        fprintf(stderr, "hex conversion failed\n");
        return 1;
    }

    printf("message: %s\n", msg);
    printf("sha256: %s\n", hex);
    print_hex(hash, SHA256_HASH_SIZE);
    return 0;
}
