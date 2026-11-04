#include "sha256.h"

#include <stdio.h>
#include <string.h>

static int failures;

static void check(int condition, const char *name)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", name);
        ++failures;
    }
}

static int from_hex(const char *hex, uint8_t *out, size_t out_len)
{
    size_t i;
    for (i = 0u; i < out_len; ++i) {
        unsigned value;
        if (sscanf(hex + i * 2u, "%2x", &value) != 1) {
            return 0;
        }
        out[i] = (uint8_t)value;
    }
    return hex[out_len * 2u] == '\0';
}

static void check_sha256(const uint8_t *data, size_t data_len,
                         const char *expected_hex, const char *name)
{
    uint8_t digest[SHA256_HASH_SIZE];
    uint8_t expected[SHA256_HASH_SIZE];
    sha256_compute(data, data_len, digest);
    check(from_hex(expected_hex, expected, sizeof(expected)) &&
          memcmp(digest, expected, sizeof(digest)) == 0, name);
}

static void check_hmac(const uint8_t *key, size_t key_len,
                       const uint8_t *data, size_t data_len,
                       const char *expected_hex, const char *name)
{
    uint8_t digest[SHA256_HASH_SIZE];
    uint8_t expected[SHA256_HASH_SIZE];
    int rc = sha256_hmac(key, key_len, data, data_len, digest);
    if (rc == 0 &&
        (!from_hex(expected_hex, expected, sizeof(expected)) ||
         memcmp(digest, expected, sizeof(digest)) != 0)) {
        size_t i;
        fprintf(stderr, "Actual %s: ", name);
        for (i = 0u; i < sizeof(digest); ++i) {
            fprintf(stderr, "%02x", digest[i]);
        }
        fputc('\n', stderr);
    }
    check(rc == 0 &&
          from_hex(expected_hex, expected, sizeof(expected)) &&
          memcmp(digest, expected, sizeof(digest)) == 0, name);
}

int main(void)
{
    static const uint8_t abc[] = "abc";
    static const uint8_t hello[] = "hello world";
    static const uint8_t jefe_key[] = "Jefe";
    static const uint8_t jefe_message[] = "what do ya want for nothing?";
    static const uint8_t long_message[] =
        "This is a test using a larger than block-size key and a larger than "
        "block-size data. The key needs to be hashed before being used by "
        "the HMAC algorithm.";
    uint8_t short_key[20];
    uint8_t long_key[131];
    uint8_t repeated[128];
    uint8_t digest[SHA256_HASH_SIZE];

    memset(repeated, 'a', sizeof(repeated));
    check_sha256(NULL, 0u,
                 "e3b0c44298fc1c149afbf4c8996fb924"
                 "27ae41e4649b934ca495991b7852b855",
                 "SHA-256 empty message vector");
    check_sha256(abc, sizeof(abc) - 1u,
                 "ba7816bf8f01cfea414140de5dae2223"
                 "b00361a396177a9cb410ff61f20015ad",
                 "SHA-256 abc vector");
    check_sha256(hello, sizeof(hello) - 1u,
                 "b94d27b9934d3e08a52e52d7da7dabfa"
                 "c484efe37a5380ee9088f7ace2efcde9",
                 "SHA-256 hello world vector");
    check_sha256(repeated, 55u,
                 "9f4390f8d30c2dd92ec9f095b65e2b9a"
                 "e9b0a925a5258e241c9f1e910f734318",
                 "SHA-256 55-byte padding boundary");
    check_sha256(repeated, 56u,
                 "b35439a4ac6f0948b6d6f9e3c6af0f5f"
                 "590ce20f1bde7090ef7970686ec6738a",
                 "SHA-256 56-byte padding boundary");
    check_sha256(repeated, 63u,
                 "7d3e74a05d7db15bce4ad9ec0658ea98"
                 "e3f06eeecf16b4c6fff2da457ddc2f34",
                 "SHA-256 63-byte padding boundary");
    check_sha256(repeated, 64u,
                 "ffe054fe7ae0cb6dc65c3af9b61d5209"
                 "f439851db43d0ba5997337df154668eb",
                 "SHA-256 64-byte block boundary");
    check_sha256(repeated, 65u,
                 "635361c48bb9eab14198e76ea8ab7f1a"
                 "41685d6ad62aa9146d301d4f17eb0ae0",
                 "SHA-256 65-byte block boundary");
    check_sha256(repeated, sizeof(repeated),
                 "6836cf13bac400e9105071cd6af47084"
                 "dfacad4e5e302c94bfed24e013afb73e",
                 "SHA-256 two-block input");

    memset(short_key, 0x0b, sizeof(short_key));
    check_hmac(short_key, sizeof(short_key),
               (const uint8_t *)"Hi There", 8u,
               "b0344c61d8db38535ca8afceaf0bf12b"
               "881dc200c9833da726e9376c2e32cff7",
               "HMAC-SHA-256 RFC 4231 case 1");
    check_hmac(jefe_key, sizeof(jefe_key) - 1u,
               jefe_message, sizeof(jefe_message) - 1u,
               "5bdcc146bf60754e6a042426089575c7"
               "5a003f089d2739839dec58b964ec3843",
               "HMAC-SHA-256 RFC 4231 case 2");

    memset(long_key, 0xaa, sizeof(long_key));
    check_hmac(long_key, sizeof(long_key),
               (const uint8_t *)
                   "Test Using Larger Than Block-Size Key - Hash Key First",
               strlen("Test Using Larger Than Block-Size Key - Hash Key First"),
               "60e431591ee0b67f0d8a26aacbf5b77f"
               "8e0bc6213728c5140546040f0ee37f54",
               "HMAC-SHA-256 RFC 4231 case 6");
    check_hmac(long_key, sizeof(long_key), long_message,
               sizeof(long_message) - 1u,
               "9b09ffa71b942fcb27635fbcd5b0e944"
               "bfdc63644f0713938a7f51535c3a35e2",
               "HMAC-SHA-256 RFC 4231 case 7 long message");
    check_hmac(short_key, sizeof(short_key), NULL, 0u,
               "999a901219f032cd497cadb5e6051e97"
               "b6a29ab297bd6ae722bd6062a2f59542",
               "HMAC-SHA-256 empty message accepts NULL data");
    check(sha256_hmac(short_key, sizeof(short_key), NULL, 1u, digest) == -1,
          "HMAC rejects NULL data for nonempty message");
    check(sha256_hmac(NULL, 0u, abc, sizeof(abc) - 1u, digest) == -1,
          "HMAC rejects NULL key");
    check(sha256_hmac(short_key, sizeof(short_key), abc, sizeof(abc) - 1u,
                      NULL) == -1,
          "HMAC rejects NULL output");

    if (failures != 0) {
        fprintf(stderr, "%d SHA-256/HMAC test(s) failed.\n", failures);
        return 1;
    }
    puts("All SHA-256 and HMAC tests passed.");
    return 0;
}
