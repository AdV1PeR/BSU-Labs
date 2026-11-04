#include "cipher.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define LATIN_ALPHABET_SIZE 26u
#define RUSSIAN_ALPHABET_SIZE 33u

typedef struct {
    uint32_t codepoint;
    size_t width;
} Utf8Character;

static int utf8_decode(const unsigned char *input, size_t remaining,
                       Utf8Character *character)
{
    unsigned char first;
    uint32_t codepoint;
    size_t width;
    size_t i;

    if (input == NULL || character == NULL || remaining == 0u) {
        return 0;
    }

    first = input[0];
    if (first <= 0x7fu) {
        codepoint = first;
        width = 1u;
    } else if (first >= 0xc2u && first <= 0xdfu) {
        codepoint = (uint32_t)(first & 0x1fu);
        width = 2u;
    } else if (first >= 0xe0u && first <= 0xefu) {
        codepoint = (uint32_t)(first & 0x0fu);
        width = 3u;
    } else if (first >= 0xf0u && first <= 0xf4u) {
        codepoint = (uint32_t)(first & 0x07u);
        width = 4u;
    } else {
        return 0;
    }

    if (remaining < width) {
        return 0;
    }
    for (i = 1u; i < width; ++i) {
        if ((input[i] & 0xc0u) != 0x80u) {
            return 0;
        }
        codepoint = (codepoint << 6u) | (uint32_t)(input[i] & 0x3fu);
    }

    if ((width == 2u && codepoint < 0x80u) ||
        (width == 3u && codepoint < 0x800u) ||
        (width == 4u && codepoint < 0x10000u) ||
        (codepoint >= 0xd800u && codepoint <= 0xdfffu) ||
        codepoint > 0x10ffffu) {
        return 0;
    }

    character->codepoint = codepoint;
    character->width = width;
    return 1;
}

static size_t utf8_encode(uint32_t codepoint, char *output)
{
    if (codepoint <= 0x7fu) {
        output[0] = (char)codepoint;
        return 1u;
    }
    if (codepoint <= 0x7ffu) {
        output[0] = (char)(0xc0u | (codepoint >> 6u));
        output[1] = (char)(0x80u | (codepoint & 0x3fu));
        return 2u;
    }
    if (codepoint <= 0xffffu) {
        output[0] = (char)(0xe0u | (codepoint >> 12u));
        output[1] = (char)(0x80u | ((codepoint >> 6u) & 0x3fu));
        output[2] = (char)(0x80u | (codepoint & 0x3fu));
        return 3u;
    }
    output[0] = (char)(0xf0u | (codepoint >> 18u));
    output[1] = (char)(0x80u | ((codepoint >> 12u) & 0x3fu));
    output[2] = (char)(0x80u | ((codepoint >> 6u) & 0x3fu));
    output[3] = (char)(0x80u | (codepoint & 0x3fu));
    return 4u;
}

static int alphabet_position(uint32_t codepoint, size_t *position,
                             size_t *alphabet_size, uint32_t *alphabet_start,
                             int *is_upper)
{
    if (codepoint >= (uint32_t)'A' && codepoint <= (uint32_t)'Z') {
        *position = (size_t)(codepoint - (uint32_t)'A');
        *alphabet_size = LATIN_ALPHABET_SIZE;
        *alphabet_start = (uint32_t)'A';
        *is_upper = 1;
        return 1;
    }
    if (codepoint >= (uint32_t)'a' && codepoint <= (uint32_t)'z') {
        *position = (size_t)(codepoint - (uint32_t)'a');
        *alphabet_size = LATIN_ALPHABET_SIZE;
        *alphabet_start = (uint32_t)'a';
        *is_upper = 0;
        return 1;
    }

    if (codepoint == 0x0401u) {
        *position = 6u;
        *alphabet_size = RUSSIAN_ALPHABET_SIZE;
        *alphabet_start = 0x0410u;
        *is_upper = 1;
        return 1;
    }
    if (codepoint == 0x0451u) {
        *position = 6u;
        *alphabet_size = RUSSIAN_ALPHABET_SIZE;
        *alphabet_start = 0x0430u;
        *is_upper = 0;
        return 1;
    }
    if (codepoint >= 0x0410u && codepoint <= 0x042fu) {
        *position = (size_t)(codepoint - 0x0410u);
        if (*position >= 6u) {
            ++*position;
        }
        *alphabet_size = RUSSIAN_ALPHABET_SIZE;
        *alphabet_start = 0x0410u;
        *is_upper = 1;
        return 1;
    }
    if (codepoint >= 0x0430u && codepoint <= 0x044fu) {
        *position = (size_t)(codepoint - 0x0430u);
        if (*position >= 6u) {
            ++*position;
        }
        *alphabet_size = RUSSIAN_ALPHABET_SIZE;
        *alphabet_start = 0x0430u;
        *is_upper = 0;
        return 1;
    }
    return 0;
}

static uint32_t alphabet_character(size_t position, size_t alphabet_size,
                                   uint32_t alphabet_start, int is_upper)
{
    (void)is_upper;
    if (alphabet_size == RUSSIAN_ALPHABET_SIZE) {
        if (position == 6u) {
            return alphabet_start == 0x0410u ? 0x0401u : 0x0451u;
        }
        if (position > 6u) {
            --position;
        }
    }
    return alphabet_start + (uint32_t)position;
}

static int validate_utf8(const char *text, size_t text_length)
{
    size_t offset = 0u;

    while (offset < text_length) {
        Utf8Character character;
        if (!utf8_decode((const unsigned char *)text + offset,
                         text_length - offset, &character)) {
            return 0;
        }
        offset += character.width;
    }
    return 1;
}

static int validate_key(const char *key, size_t key_length,
                        size_t *letter_count)
{
    size_t offset = 0u;
    size_t count = 0u;

    while (offset < key_length) {
        Utf8Character character;
        size_t position;
        size_t alphabet_size;
        uint32_t alphabet_start;
        int is_upper;

        if (!utf8_decode((const unsigned char *)key + offset,
                         key_length - offset, &character) ||
            !alphabet_position(character.codepoint, &position, &alphabet_size,
                               &alphabet_start, &is_upper)) {
            return 0;
        }
        (void)position;
        (void)alphabet_size;
        (void)alphabet_start;
        (void)is_upper;
        ++count;
        offset += character.width;
    }

    *letter_count = count;
    return count != 0u;
}

static int apply_cipher(const char *input, char *output, size_t output_size,
                        int shift, const char *key, int decrypt)
{
    size_t input_length;
    size_t key_length = 0u;
    size_t key_letter_count = 0u;
    size_t offset = 0u;
    size_t key_position = 0u;
    size_t key_read_offset = 0u;
    size_t key_index = 0u;
    unsigned char *key_shifts = NULL;

    if (input == NULL || output == NULL) {
        return 1;
    }

    input_length = strlen(input);
    if (output_size < input_length + 1u || !validate_utf8(input, input_length)) {
        return 1;
    }

    if (key != NULL) {
        key_length = strlen(key);
        if (!validate_utf8(key, key_length) ||
            !validate_key(key, key_length, &key_letter_count)) {
            return 1;
        }
        if (key_letter_count > SIZE_MAX / sizeof(*key_shifts)) {
            return 1;
        }
        key_shifts = (unsigned char *)malloc(key_letter_count *
                                             sizeof(*key_shifts));
        if (key_shifts == NULL) {
            return 1;
        }
        while (key_read_offset < key_length) {
            Utf8Character character;
            size_t position;
            size_t alphabet_size;
            uint32_t alphabet_start;
            int is_upper;

            if (!utf8_decode((const unsigned char *)key + key_read_offset,
                             key_length - key_read_offset, &character) ||
                !alphabet_position(character.codepoint, &position,
                                   &alphabet_size, &alphabet_start,
                                   &is_upper)) {
                free(key_shifts);
                return 1;
            }
            key_shifts[key_index++] = (unsigned char)position;
            key_read_offset += character.width;
        }
    }

    while (offset < input_length) {
        Utf8Character character;
        size_t position;
        size_t alphabet_size;
        uint32_t alphabet_start;
        int is_upper;

        if (!utf8_decode((const unsigned char *)input + offset,
                         input_length - offset, &character)) {
            free(key_shifts);
            return 1;
        }

        if (alphabet_position(character.codepoint, &position, &alphabet_size,
                              &alphabet_start, &is_upper)) {
            long normalized_shift;
            size_t amount;

            if (key_shifts != NULL) {
                amount = (size_t)key_shifts[key_position % key_letter_count] %
                         alphabet_size;
                ++key_position;
                normalized_shift = (long)amount;
            } else {
                normalized_shift = (long)shift % (long)alphabet_size;
                if (normalized_shift < 0) {
                    normalized_shift += (long)alphabet_size;
                }
            }

            if (decrypt) {
                position = (position + alphabet_size -
                            (size_t)normalized_shift) % alphabet_size;
            } else {
                position = (position + (size_t)normalized_shift) %
                           alphabet_size;
            }
            character.codepoint = alphabet_character(position, alphabet_size,
                                                       alphabet_start, is_upper);
            (void)utf8_encode(character.codepoint, output + offset);
        } else {
            memcpy(output + offset, input + offset, character.width);
        }
        offset += character.width;
    }
    output[input_length] = '\0';
    free(key_shifts);
    return 0;
}

int caesar_encrypt_sized(const char *plaintext, char *ciphertext,
                         size_t ciphertext_size, int key)
{
    return apply_cipher(plaintext, ciphertext, ciphertext_size, key, NULL, 0);
}

int caesar_decrypt_sized(const char *ciphertext, char *plaintext,
                         size_t plaintext_size, int key)
{
    return apply_cipher(ciphertext, plaintext, plaintext_size, key, NULL, 1);
}

int vigenere_encrypt_sized(const char *plaintext, char *ciphertext,
                           size_t ciphertext_size, const char *key)
{
    if (key == NULL) {
        return 1;
    }
    return apply_cipher(plaintext, ciphertext, ciphertext_size, 0, key, 0);
}

int vigenere_decrypt_sized(const char *ciphertext, char *plaintext,
                           size_t plaintext_size, const char *key)
{
    if (key == NULL) {
        return 1;
    }
    return apply_cipher(ciphertext, plaintext, plaintext_size, 0, key, 1);
}

int caesar_encrypt(const char *plaintext, char *ciphertext, int key)
{
    if (plaintext == NULL) {
        return 1;
    }
    return caesar_encrypt_sized(plaintext, ciphertext, strlen(plaintext) + 1u,
                                key);
}

int caesar_decrypt(const char *ciphertext, char *plaintext, int key)
{
    if (ciphertext == NULL) {
        return 1;
    }
    return caesar_decrypt_sized(ciphertext, plaintext, strlen(ciphertext) + 1u,
                                key);
}

int vigenere_encrypt(const char *plaintext, char *ciphertext, const char *key)
{
    if (plaintext == NULL) {
        return 1;
    }
    return vigenere_encrypt_sized(plaintext, ciphertext, strlen(plaintext) + 1u,
                                  key);
}

int vigenere_decrypt(const char *ciphertext, char *plaintext, const char *key)
{
    if (ciphertext == NULL) {
        return 1;
    }
    return vigenere_decrypt_sized(ciphertext, plaintext,
                                  strlen(ciphertext) + 1u, key);
}
