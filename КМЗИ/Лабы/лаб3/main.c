/*
 * Демонстрация библиотеки belt (СТБ 34.101.31):
 *   1) эталонный тест A.1-1 из приложения А стандарта;
 *   2) режимы ECB и CBC с проверкой обратимости;
 *   3) имитовставка belt-mac и её чувствительность к изменению сообщения;
 *   4) режим командной строки с вводом сообщения, ключа и IV.
 */

#include "belt.h"

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Вспомогательные функции                                            */
/* ------------------------------------------------------------------ */

static void print_hex(const uint8_t *data, size_t len)
{
    size_t i;
    for (i = 0; i < len; ++i) {
        printf("%02x", data[i]);
    }
    printf("\n");
}

static int hex_digit(int c)
{
    if (c >= '0' && c <= '9') {
        return c - '0';
    }
    if (c >= 'a' && c <= 'f') {
        return c - 'a' + 10;
    }
    if (c >= 'A' && c <= 'F') {
        return c - 'A' + 10;
    }
    return -1;
}

/* Разбор строки из 2*n шестнадцатеричных цифр (пробелы пропускаются). */
static int parse_hex(const char *text, uint8_t *out, size_t n)
{
    size_t produced = 0u;
    int high = -1;

    while (*text != '\0') {
        int value;
        if (isspace((unsigned char)*text)) {
            ++text;
            continue;
        }
        value = hex_digit((unsigned char)*text);
        if (value < 0) {
            return 0;
        }
        if (high < 0) {
            high = value;
        } else {
            if (produced >= n) {
                return 0;
            }
            out[produced++] = (uint8_t)((high << 4) | value);
            high = -1;
        }
        ++text;
    }
    return produced == n && high < 0;
}

static uint8_t *read_file(const char *path, size_t *length)
{
    FILE *file = fopen(path, "rb");
    uint8_t *data = NULL;
    size_t capacity = 0u;
    size_t used = 0u;
    int character;

    if (file == NULL) {
        perror("Не удалось открыть файл");
        return NULL;
    }
    while ((character = fgetc(file)) != EOF) {
        if (used == capacity) {
            size_t next = capacity == 0u ? 256u : capacity * 2u;
            uint8_t *grown = realloc(data, next);
            if (grown == NULL) {
                free(data);
                fclose(file);
                return NULL;
            }
            data = grown;
            capacity = next;
        }
        data[used++] = (uint8_t)character;
    }
    if (ferror(file)) {
        free(data);
        fclose(file);
        return NULL;
    }
    fclose(file);
    {
        uint8_t *terminated = realloc(data, used + 1u);
        if (terminated == NULL) {
            free(data);
            return NULL;
        }
        data = terminated;
        data[used] = 0u;
    }
    *length = used;
    return data;
}

/* ------------------------------------------------------------------ */
/* Демонстрация стандартного вектора                                  */
/* ------------------------------------------------------------------ */

static int demo_standard_vector(void)
{
    static const uint8_t key[BELT_KEY_SIZE] = {
        0xE9, 0xDE, 0xE7, 0x2C, 0x8F, 0x0C, 0x0F, 0xA6,
        0x2D, 0xDB, 0x49, 0xF4, 0x6F, 0x73, 0x96, 0x47,
        0x06, 0x07, 0x53, 0x16, 0xED, 0x24, 0x7A, 0x37,
        0x39, 0xCB, 0xA3, 0x83, 0x03, 0xA9, 0x8B, 0xF6
    };
    static const uint8_t plain[BELT_BLOCK_SIZE] = {
        0xB1, 0x94, 0xBA, 0xC8, 0x0A, 0x08, 0xF5, 0x3B,
        0x36, 0x6D, 0x00, 0x8E, 0x58, 0x4A, 0x5D, 0xE4
    };
    static const uint8_t expected[BELT_BLOCK_SIZE] = {
        0x69, 0xCC, 0xA1, 0xC9, 0x35, 0x57, 0xC9, 0xE3,
        0xD6, 0x6B, 0xC3, 0xE0, 0xFA, 0x88, 0xFA, 0x6E
    };
    uint8_t cipher[BELT_BLOCK_SIZE];
    uint8_t restored[BELT_BLOCK_SIZE];

    belt_encrypt_block(plain, key, cipher);
    belt_decrypt_block(cipher, key, restored);

    printf("[1] Эталонный тест A.1-1 (СТБ 34.101.31)\n");
    printf("    открытый блок : ");
    print_hex(plain, BELT_BLOCK_SIZE);
    printf("    шифрблок      : ");
    print_hex(cipher, BELT_BLOCK_SIZE);
    printf("    ожидание      : ");
    print_hex(expected, BELT_BLOCK_SIZE);
    printf("    расшифрование : ");
    print_hex(restored, BELT_BLOCK_SIZE);
    if (memcmp(cipher, expected, BELT_BLOCK_SIZE) != 0 ||
        memcmp(restored, plain, BELT_BLOCK_SIZE) != 0) {
        fputs("    ОШИБКА: результат не совпал с эталоном\n", stderr);
        return 1;
    }
    printf("    результат     : совпадает с эталоном\n\n");
    return 0;
}

static int demo_standard_mac(void)
{
    static const uint8_t H[160] = {
        0xB1, 0x94, 0xBA, 0xC8, 0x0A, 0x08, 0xF5, 0x3B,
        0x36, 0x6D, 0x00, 0x8E, 0x58, 0x4A, 0x5D, 0xE4,
        0x85, 0x04, 0xFA, 0x9D, 0x1B, 0xB6, 0xC7, 0xAC,
        0x25, 0x2E, 0x72, 0xC2, 0x02, 0xFD, 0xCE, 0x0D,
        0x5B, 0xE3, 0xD6, 0x12, 0x17, 0xB9, 0x61, 0x81,
        0xFE, 0x67, 0x86, 0xAD, 0x71, 0x6B, 0x89, 0x0B,
        0x5C, 0xB0, 0xC0, 0xFF, 0x33, 0xC3, 0x56, 0xB8,
        0x35, 0xC4, 0x05, 0xAE, 0xD8, 0xE0, 0x7F, 0x99,
        0xE1, 0x2B, 0xDC, 0x1A, 0xE2, 0x82, 0x57, 0xEC,
        0x70, 0x3F, 0xCC, 0xF0, 0x95, 0xEE, 0x8D, 0xF1,
        0xC1, 0xAB, 0x76, 0x38, 0x9F, 0xE6, 0x78, 0xCA,
        0xF7, 0xC6, 0xF8, 0x60, 0xD5, 0xBB, 0x9C, 0x4F,
        0xF3, 0x3C, 0x65, 0x7B, 0x63, 0x7C, 0x30, 0x6A,
        0xDD, 0x4E, 0xA7, 0x79, 0x9E, 0xB2, 0x3D, 0x31,
        0x3E, 0x98, 0xB5, 0x6E, 0x27, 0xD3, 0xBC, 0xCF,
        0x59, 0x1E, 0x18, 0x1F, 0x4C, 0x5A, 0xB7, 0x93,
        0xE9, 0xDE, 0xE7, 0x2C, 0x8F, 0x0C, 0x0F, 0xA6,
        0x2D, 0xDB, 0x49, 0xF4, 0x6F, 0x73, 0x96, 0x47,
        0x06, 0x07, 0x53, 0x16, 0xED, 0x24, 0x7A, 0x37,
        0x39, 0xCB, 0xA3, 0x83, 0x03, 0xA9, 0x8B, 0xF6
    };
    uint8_t mac[BELT_MAC_SIZE];
    static const uint8_t expected_1[BELT_MAC_SIZE] = {
        0x72, 0x60, 0xDA, 0x60, 0x13, 0x8F, 0x96, 0xC9
    };
    static const uint8_t expected_2[BELT_MAC_SIZE] = {
        0x2D, 0xAB, 0x59, 0x77, 0x1B, 0x4B, 0x16, 0xD0
    };
    int ok = 1;

    printf("[5] Эталонные примеры имитовставки A.17 (СТБ 34.101.31)\n");
    if (belt_mac(H, 13u, H + 128, mac) != 0 ||
        memcmp(mac, expected_1, BELT_MAC_SIZE) != 0) {
        ok = 0;
    }
    printf("    MAC первых 13 байт : ");
    print_hex(mac, BELT_MAC_SIZE);
    if (belt_mac(H, 48u, H + 128, mac) != 0 ||
        memcmp(mac, expected_2, BELT_MAC_SIZE) != 0) {
        ok = 0;
    }
    printf("    MAC первых 48 байт : ");
    print_hex(mac, BELT_MAC_SIZE);
    printf("    результат          : %s\n\n",
           ok ? "совпадает с эталоном" : "ОШИБКА");
    return ok ? 0 : 1;
}

/* ------------------------------------------------------------------ */
/* Демонстрационный режим                                             */
/* ------------------------------------------------------------------ */

static int demo_modes(const uint8_t key[BELT_KEY_SIZE],
                      const char *message)
{
    uint8_t ecb_cipher[256];
    uint8_t ecb_plain[256];
    uint8_t cbc_cipher_a[256];
    uint8_t cbc_cipher_b[256];
    uint8_t cbc_plain[256];
    static const uint8_t iv_a[BELT_BLOCK_SIZE] = {
        0x10, 0x20, 0x30, 0x40, 0x50, 0x60, 0x70, 0x80,
        0x90, 0xA0, 0xB0, 0xC0, 0xD0, 0xE0, 0xF0, 0x00
    };
    static const uint8_t iv_b[BELT_BLOCK_SIZE] = {
        0x11, 0x22, 0x33, 0x44, 0x55, 0x66, 0x77, 0x88,
        0x99, 0xAA, 0xBB, 0xCC, 0xDD, 0xEE, 0xFF, 0x01
    };
    size_t message_len = strlen(message);
    size_t ecb_len = 0u;
    size_t ecb_plain_len = 0u;
    size_t cbc_a_len = 0u;
    size_t cbc_b_len = 0u;
    size_t cbc_plain_len = 0u;

    if (belt_encrypt_ecb((const uint8_t *)message, message_len, key,
                         ecb_cipher, &ecb_len) != 0 ||
        belt_decrypt_ecb(ecb_cipher, ecb_len, key,
                         ecb_plain, &ecb_plain_len) != 0) {
        fputs("ОШИБКА: режим ECB\n", stderr);
        return 1;
    }
    printf("[2] Режим ECB, сообщение \"%s\" (%zu байт)\n",
           message, message_len);
    printf("    шифртекст     : ");
    print_hex(ecb_cipher, ecb_len);
    printf("    расшифрование : %.*s (%zu байт)\n\n",
           (int)ecb_plain_len, ecb_plain, ecb_plain_len);

    if (belt_encrypt_cbc((const uint8_t *)message, message_len, key, iv_a,
                         cbc_cipher_a, &cbc_a_len) != 0 ||
        belt_encrypt_cbc((const uint8_t *)message, message_len, key, iv_b,
                         cbc_cipher_b, &cbc_b_len) != 0 ||
        belt_decrypt_cbc(cbc_cipher_a, cbc_a_len, key, iv_a,
                         cbc_plain, &cbc_plain_len) != 0) {
        fputs("ОШИБКА: режим CBC\n", stderr);
        return 1;
    }
    printf("[3] Режим CBC с разными векторами инициализации\n");
    printf("    IV A          : ");
    print_hex(iv_a, BELT_BLOCK_SIZE);
    printf("    шифртекст A   : ");
    print_hex(cbc_cipher_a, cbc_a_len);
    printf("    IV B          : ");
    print_hex(iv_b, BELT_BLOCK_SIZE);
    printf("    шифртекст B   : ");
    print_hex(cbc_cipher_b, cbc_b_len);
    printf("    тексты различаются: %s\n",
           memcmp(cbc_cipher_a, cbc_cipher_b, cbc_a_len) != 0 ? "да" : "нет");
    printf("    расшифрование : %.*s (%zu байт)\n\n",
           (int)cbc_plain_len, cbc_plain, cbc_plain_len);
    return 0;
}

static int demo_mac(const uint8_t key[BELT_KEY_SIZE], const char *message)
{
    uint8_t mac[8];
    uint8_t mac_changed[8];
    char changed[128];

    if (belt_mac((const uint8_t *)message, strlen(message), key, mac) != 0) {
        fputs("ОШИБКА: вычисление MAC\n", stderr);
        return 1;
    }
    snprintf(changed, sizeof(changed), "%s!", message);
    if (belt_mac((const uint8_t *)changed, strlen(changed), key,
                 mac_changed) != 0) {
        fputs("ОШИБКА: вычисление MAC\n", stderr);
        return 1;
    }
    printf("[4] Имитовставка belt-mac (8 байт)\n");
    printf("    MAC(\"%s\")  : ", message);
    print_hex(mac, BELT_MAC_SIZE);
    printf("    MAC(\"%s\") : ", changed);
    print_hex(mac_changed, BELT_MAC_SIZE);
    printf("    MAC различаются: %s\n",
           memcmp(mac, mac_changed, BELT_MAC_SIZE) != 0 ? "да" : "нет");
    return 0;
}

/* ------------------------------------------------------------------ */
/* Режим командной строки                                             */
/* ------------------------------------------------------------------ */

static int run_case(const uint8_t *message, size_t message_len,
                    const uint8_t key[BELT_KEY_SIZE],
                    const uint8_t iv[BELT_BLOCK_SIZE], FILE *out)
{
    size_t cipher_capacity = ((message_len + BELT_BLOCK_SIZE) /
                              BELT_BLOCK_SIZE + 1u) * BELT_BLOCK_SIZE;
    uint8_t *ecb_cipher = malloc(cipher_capacity);
    uint8_t *cbc_cipher = malloc(cipher_capacity);
    uint8_t *restored = malloc(cipher_capacity);
    size_t ecb_len = 0u;
    size_t cbc_len = 0u;
    size_t restored_len = 0u;
    uint8_t mac[BELT_MAC_SIZE];
    size_t i;
    int ok = 0;

    if (ecb_cipher == NULL || cbc_cipher == NULL || restored == NULL) {
        fprintf(out, "Недостаточно памяти.\n");
        goto cleanup;
    }
    if (belt_encrypt_ecb(message, message_len, key, ecb_cipher, &ecb_len) != 0 ||
        belt_encrypt_cbc(message, message_len, key, iv, cbc_cipher,
                         &cbc_len) != 0 ||
        belt_mac(message, message_len, key, mac) != 0) {
        fprintf(out, "Ошибка шифрования.\n");
        goto cleanup;
    }
    fprintf(out, "Сообщение (%zu байт): %.*s\n", message_len,
            (int)message_len, (const char *)message);
    fprintf(out, "Ключ: ");
    for (i = 0u; i < BELT_KEY_SIZE; ++i) {
        fprintf(out, "%02x", key[i]);
    }
    fprintf(out, "\nIV:   ");
    for (i = 0u; i < BELT_BLOCK_SIZE; ++i) {
        fprintf(out, "%02x", iv[i]);
    }
    fprintf(out, "\nECB:  ");
    for (i = 0u; i < ecb_len; ++i) {
        fprintf(out, "%02x", ecb_cipher[i]);
    }
    fprintf(out, "\nCBC:  ");
    for (i = 0u; i < cbc_len; ++i) {
        fprintf(out, "%02x", cbc_cipher[i]);
    }
    fprintf(out, "\nMAC:  ");
    for (i = 0u; i < BELT_MAC_SIZE; ++i) {
        fprintf(out, "%02x", mac[i]);
    }
    fprintf(out, "\n");

    if (belt_decrypt_ecb(ecb_cipher, ecb_len, key, restored,
                         &restored_len) != 0 ||
        restored_len != message_len ||
        memcmp(restored, message, message_len) != 0) {
        fprintf(out, "Проверка ECB: ОШИБКА\n");
        goto cleanup;
    }
    fprintf(out, "Проверка ECB: расшифрование совпало\n");
    if (belt_decrypt_cbc(cbc_cipher, cbc_len, key, iv, restored,
                         &restored_len) != 0 ||
        restored_len != message_len ||
        memcmp(restored, message, message_len) != 0) {
        fprintf(out, "Проверка CBC: ОШИБКА\n");
        goto cleanup;
    }
    fprintf(out, "Проверка CBC: расшифрование совпало\n");
    ok = 1;

cleanup:
    free(ecb_cipher);
    free(cbc_cipher);
    free(restored);
    return ok ? 0 : 1;
}

static void fill_default_key(uint8_t key[BELT_KEY_SIZE])
{
    size_t i;
    for (i = 0u; i < BELT_KEY_SIZE; ++i) {
        key[i] = (uint8_t)i;
    }
}

static int run_cli(int argc, char **argv)
{
    const char *message_text = NULL;
    const char *message_file = NULL;
    const char *key_text = NULL;
    const char *key_file = NULL;
    const char *iv_text = NULL;
    const char *iv_file = NULL;
    const char *out_path = NULL;
    uint8_t key[BELT_KEY_SIZE];
    uint8_t iv[BELT_BLOCK_SIZE];
    uint8_t *message = NULL;
    uint8_t *buffer = NULL;
    size_t message_len = 0u;
    size_t buffer_len = 0u;
    FILE *out = stdout;
    int result = 1;
    int i;

    fill_default_key(key);
    memset(iv, 0, sizeof(iv));
    for (i = 1; i < argc; ++i) {
        if ((strcmp(argv[i], "--message") == 0 ||
             strcmp(argv[i], "-m") == 0) && i + 1 < argc) {
            message_text = argv[++i];
        } else if ((strcmp(argv[i], "--message-file") == 0 ||
                    strcmp(argv[i], "-M") == 0) && i + 1 < argc) {
            message_file = argv[++i];
        } else if ((strcmp(argv[i], "--key") == 0 ||
                    strcmp(argv[i], "-k") == 0) && i + 1 < argc) {
            key_text = argv[++i];
        } else if ((strcmp(argv[i], "--key-file") == 0 ||
                    strcmp(argv[i], "-K") == 0) && i + 1 < argc) {
            key_file = argv[++i];
        } else if ((strcmp(argv[i], "--iv") == 0 ||
                    strcmp(argv[i], "-v") == 0) && i + 1 < argc) {
            iv_text = argv[++i];
        } else if ((strcmp(argv[i], "--iv-file") == 0 ||
                    strcmp(argv[i], "-V") == 0) && i + 1 < argc) {
            iv_file = argv[++i];
        } else if ((strcmp(argv[i], "--out") == 0 ||
                    strcmp(argv[i], "-o") == 0) && i + 1 < argc) {
            out_path = argv[++i];
        } else {
            fprintf(stderr, "Неизвестный аргумент: %s\n", argv[i]);
            return 1;
        }
    }

    if (key_file != NULL) {
        buffer = read_file(key_file, &buffer_len);
        if (buffer == NULL) {
            return 1;
        }
        if (!parse_hex((char *)buffer, key, BELT_KEY_SIZE)) {
            fputs("Ключевой файл должен содержать 64 hex-цифры.\n", stderr);
            goto cleanup;
        }
        free(buffer);
        buffer = NULL;
    } else if (key_text != NULL) {
        if (!parse_hex(key_text, key, BELT_KEY_SIZE)) {
            fputs("Ключ должен содержать 64 hex-цифры.\n", stderr);
            return 1;
        }
    }

    if (iv_file != NULL) {
        buffer = read_file(iv_file, &buffer_len);
        if (buffer == NULL) {
            return 1;
        }
        if (!parse_hex((char *)buffer, iv, BELT_BLOCK_SIZE)) {
            fputs("Файл IV должен содержать 32 hex-цифры.\n", stderr);
            goto cleanup;
        }
        free(buffer);
        buffer = NULL;
    } else if (iv_text != NULL) {
        if (!parse_hex(iv_text, iv, BELT_BLOCK_SIZE)) {
            fputs("IV должен содержать 32 hex-цифры.\n", stderr);
            return 1;
        }
    }

    if (message_file != NULL) {
        message = read_file(message_file, &message_len);
        if (message == NULL) {
            return 1;
        }
    } else if (message_text != NULL) {
        message_len = strlen(message_text);
        message = malloc(message_len + 1u);
        if (message == NULL) {
            return 1;
        }
        memcpy(message, message_text, message_len + 1u);
    } else {
        static uint8_t default_message[] = "Hello BELT world!";
        message_len = sizeof(default_message) - 1u;
        message = malloc(message_len);
        if (message == NULL) {
            return 1;
        }
        memcpy(message, default_message, message_len);
    }

    if (out_path != NULL) {
        out = fopen(out_path, "w");
        if (out == NULL) {
            perror("Не удалось открыть выходной файл");
            goto cleanup;
        }
    }
    result = run_case(message, message_len, key, iv, out);
    if (out != stdout) {
        fclose(out);
    }

cleanup:
    free(buffer);
    free(message);
    return result;
}

int main(int argc, char **argv)
{
    uint8_t key[BELT_KEY_SIZE];
    const char *message = "Hello BELT world!";

    if (argc > 1) {
        return run_cli(argc, argv);
    }

    fill_default_key(key);
    printf("Библиотека BELT (СТБ 34.101.31)\n");
    printf("ключ режимов: ");
    print_hex(key, BELT_KEY_SIZE);
    printf("\n");

    if (demo_standard_vector() != 0 ||
        demo_modes(key, message) != 0 ||
        demo_mac(key, message) != 0 ||
        demo_standard_mac() != 0) {
        return 1;
    }
    printf("\nВсе проверки пройдены.\n");
    return 0;
}
