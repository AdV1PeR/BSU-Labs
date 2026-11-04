#include "cipher.h"

#include <limits.h>
#include <stdio.h>
#include <string.h>

static int failures = 0;

static void expect_string(const char *name, const char *actual,
                          const char *expected)
{
    if (strcmp(actual, expected) != 0) {
        fprintf(stderr, "FAIL: %s: expected \"%s\", got \"%s\"\n",
                name, expected, actual);
        ++failures;
    }
}

static void expect_error(const char *name, int result)
{
    if (result == 0) {
        fprintf(stderr, "FAIL: %s: expected an error\n", name);
        ++failures;
    }
}

int main(void)
{
    char output[128];
    char in_place[128];
    const char malformed_utf8[] = {(char)0xc0, '\0'};
    const char *message = "Hello, World!";

    if (caesar_encrypt_sized("Abc XYZ", output, sizeof(output), 3) != 0) {
        fprintf(stderr, "FAIL: Caesar encryption returned an error\n");
        ++failures;
    } else {
        expect_string("Caesar Latin encryption", output, "Def ABC");
    }

    if (caesar_encrypt_sized("Ёж, Яя!", output, sizeof(output), 1) != 0) {
        fprintf(stderr, "FAIL: Russian Caesar encryption returned an error\n");
        ++failures;
    } else {
        expect_string("Caesar Russian encryption", output, "Жз, Аа!");
    }

    if (caesar_encrypt_sized("Aé 😀", output, sizeof(output), 1) != 0) {
        fprintf(stderr, "FAIL: Unicode pass-through returned an error\n");
        ++failures;
    } else {
        expect_string("Unicode pass-through", output, "Bé 😀");
    }

    if (caesar_encrypt_sized("", output, sizeof(output), INT_MIN) != 0) {
        fprintf(stderr, "FAIL: empty text returned an error\n");
        ++failures;
    } else {
        expect_string("empty text", output, "");
    }

    if (vigenere_encrypt_sized("HELLO", output, sizeof(output), "KEY") != 0) {
        fprintf(stderr, "FAIL: Vigenere encryption returned an error\n");
        ++failures;
    } else {
        expect_string("Vigenere standard vector", output, "RIJVS");
    }

    if (vigenere_encrypt_sized("A-B!", output, sizeof(output), "BC") != 0) {
        fprintf(stderr, "FAIL: Vigenere punctuation encryption returned an error\n");
        ++failures;
    } else {
        expect_string("Vigenere skips punctuation", output, "B-D!");
    }

    if (vigenere_encrypt_sized("абв", output, sizeof(output), "Б") != 0) {
        fprintf(stderr, "FAIL: Russian Vigenere encryption returned an error\n");
        ++failures;
    } else {
        expect_string("Vigenere Russian encryption", output, "бвг");
    }

    if (vigenere_encrypt_sized(message, output, sizeof(output), "Ключ") != 0 ||
        vigenere_decrypt_sized(output, in_place, sizeof(in_place), "Ключ") !=
            0) {
        fprintf(stderr, "FAIL: Vigenere round trip returned an error\n");
        ++failures;
    } else {
        expect_string("Vigenere round trip", in_place, message);
    }

    strcpy(in_place, "Abc Ёж!");
    if (caesar_encrypt_sized(in_place, in_place, sizeof(in_place), 7) != 0) {
        fprintf(stderr, "FAIL: in-place Caesar returned an error\n");
        ++failures;
    } else if (caesar_decrypt_sized(in_place, in_place, sizeof(in_place), 7) !=
               0) {
        fprintf(stderr, "FAIL: in-place Caesar decryption returned an error\n");
        ++failures;
    } else {
        expect_string("in-place round trip", in_place, "Abc Ёж!");
    }

    if (caesar_encrypt_sized("A", output, sizeof(output), INT_MIN) != 0) {
        fprintf(stderr, "FAIL: INT_MIN Caesar key returned an error\n");
        ++failures;
    } else if (caesar_decrypt_sized(output, in_place, sizeof(in_place),
                                    INT_MIN) != 0) {
        fprintf(stderr, "FAIL: INT_MIN Caesar inverse returned an error\n");
        ++failures;
    } else {
        expect_string("INT_MIN Caesar round trip", in_place, "A");
    }

    if (caesar_encrypt_sized("A", output, sizeof(output), INT_MAX) != 0 ||
        caesar_decrypt_sized(output, in_place, sizeof(in_place), INT_MAX) != 0) {
        fprintf(stderr, "FAIL: INT_MAX Caesar round trip returned an error\n");
        ++failures;
    } else {
        expect_string("INT_MAX Caesar round trip", in_place, "A");
    }

    expect_error("empty Vigenere key",
                 vigenere_encrypt_sized("text", output, sizeof(output), ""));
    expect_error("nonalphabetic Vigenere key",
                 vigenere_encrypt_sized("text", output, sizeof(output), "K1"));
    expect_error("malformed UTF-8",
                 caesar_encrypt_sized(malformed_utf8, output, sizeof(output),
                                      1));
    expect_error("undersized output",
                 caesar_encrypt_sized("ABC", output, 3u, 1));

    if (failures != 0) {
        fprintf(stderr, "%d test(s) failed\n", failures);
        return 1;
    }
    puts("All cipher tests passed.");
    return 0;
}
