/*
 * Демонстрация библиотеки SHA-256 (FIPS PUB 180-4):
 *   1) контрольные векторы SHA-256 для пустого сообщения, "abc" и "hello world";
 *   2) потоковое хеширование миллиона байтов и сравнение с однократным вызовом;
 *   3) HMAC-SHA256 по контрольным примерам RFC 4231;
 *   4) режим командной строки с вводом сообщения и ключа из строки или файла.
 */

#include "sha256.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Вспомогательные функции                                            */
/* ------------------------------------------------------------------ */

/* Чтение файла целиком; в конец добавляется нулевой байт для удобства. */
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

static int digest_to_hex(const uint8_t digest[SHA256_HASH_SIZE],
                         char hex[SHA256_HASH_SIZE * 2 + 1])
{
    return sha256_hash_to_hex(digest, hex, SHA256_HASH_SIZE * 2u + 1u);
}

/* ------------------------------------------------------------------ */
/* Контрольные векторы                                                */
/* ------------------------------------------------------------------ */

struct vector {
    const char *name;
    const uint8_t *data;
    size_t len;
    const char *expected;
};

static int demo_vectors(void)
{
    static const uint8_t abc[] = "abc";
    static const uint8_t hello[] = "hello world";
    static const struct vector vectors[] = {
        {"пустое сообщение", NULL, 0u,
         "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"},
        {"abc", abc, 3u,
         "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"},
        {"hello world", hello, 11u,
         "b94d27b9934d3e08a52e52d7da7dabfac484efe37a5380ee9088f7ace2efcde9"}
    };
    size_t count = sizeof(vectors) / sizeof(vectors[0]);
    size_t i;
    int ok = 1;

    printf("[1] Контрольные векторы SHA-256 (FIPS PUB 180-4)\n");
    for (i = 0u; i < count; ++i) {
        uint8_t digest[SHA256_HASH_SIZE];
        char hex[SHA256_HASH_SIZE * 2u + 1u];

        sha256_compute(vectors[i].data, vectors[i].len, digest);
        if (digest_to_hex(digest, hex) != 0 ||
            strcmp(hex, vectors[i].expected) != 0) {
            ok = 0;
        }
        printf("    %-17s : %s\n", vectors[i].name, hex);
    }
    printf("    результат         : %s\n\n",
           ok ? "совпадает с эталоном" : "ОШИБКА");
    return ok ? 0 : 1;
}

/* ------------------------------------------------------------------ */
/* Потоковое хеширование                                              */
/* ------------------------------------------------------------------ */

static int demo_streaming(void)
{
    static const size_t total = 1000000u;
    static const size_t chunk = 1000u;
    static const char expected[] =
        "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0";
    uint8_t *data = malloc(total);
    uint8_t whole[SHA256_HASH_SIZE];
    uint8_t streamed[SHA256_HASH_SIZE];
    char hex_whole[SHA256_HASH_SIZE * 2u + 1u];
    char hex_streamed[SHA256_HASH_SIZE * 2u + 1u];
    SHA256_CTX ctx;
    size_t offset;
    int ok;

    if (data == NULL) {
        fputs("Недостаточно памяти для буфера.\n", stderr);
        return 1;
    }
    memset(data, 'a', total);

    sha256_compute(data, total, whole);
    sha256_init(&ctx);
    for (offset = 0u; offset < total; offset += chunk) {
        size_t part = total - offset < chunk ? total - offset : chunk;
        sha256_update(&ctx, data + offset, part);
    }
    sha256_final(&ctx, streamed);

    digest_to_hex(whole, hex_whole);
    digest_to_hex(streamed, hex_streamed);
    ok = memcmp(whole, streamed, SHA256_HASH_SIZE) == 0 &&
         strcmp(hex_whole, expected) == 0;

    printf("[2] Потоковое хеширование миллиона байт (символ 'a')\n");
    printf("    однократный вызов : %s\n", hex_whole);
    printf("    блоками по %zu байт: %s\n", chunk, hex_streamed);
    printf("    эталон FIPS       : %s\n", expected);
    printf("    результат         : %s\n\n",
           ok ? "оба способа совпали" : "ОШИБКА");

    free(data);
    return ok ? 0 : 1;
}

/* ------------------------------------------------------------------ */
/* HMAC-SHA256                                                        */
/* ------------------------------------------------------------------ */

static int demo_hmac(void)
{
    static const uint8_t jefe_key[] = "Jefe";
    static const uint8_t jefe_data[] = "what do ya want for nothing?";
    static const char jefe_expected[] =
        "5bdcc146bf60754e6a042426089575c75a003f089d2739839dec58b964ec3843";
    uint8_t key20[20];
    uint8_t digest[SHA256_HASH_SIZE];
    char hex[SHA256_HASH_SIZE * 2u + 1u];
    int ok = 1;

    memset(key20, 0x0b, sizeof(key20));

    printf("[3] HMAC-SHA256 (RFC 4231)\n");
    if (sha256_hmac(jefe_key, sizeof(jefe_key) - 1u, jefe_data,
                    sizeof(jefe_data) - 1u, digest) != 0) {
        return 1;
    }
    digest_to_hex(digest, hex);
    if (strcmp(hex, jefe_expected) != 0) {
        ok = 0;
    }
    printf("    пример 1, ключ \"Jefe\"     : %s\n", hex);

    if (sha256_hmac(key20, sizeof(key20), (const uint8_t *)"Hi There",
                    sizeof("Hi There") - 1u, digest) != 0) {
        return 1;
    }
    digest_to_hex(digest, hex);
    if (strcmp(hex,
               "b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7") != 0) {
        ok = 0;
    }
    printf("    пример 2, ключ 0x0b*20      : %s\n", hex);
    printf("    результат                  : %s\n\n",
           ok ? "совпадает с эталоном" : "ОШИБКА");
    return ok ? 0 : 1;
}

/* ------------------------------------------------------------------ */
/* Режим командной строки                                             */
/* ------------------------------------------------------------------ */

static int run_case(const uint8_t *message, size_t message_len,
                    const uint8_t *key, size_t key_len, int use_hmac,
                    FILE *out)
{
    uint8_t digest[SHA256_HASH_SIZE];
    char hex[SHA256_HASH_SIZE * 2u + 1u];

    if (use_hmac) {
        if (sha256_hmac(key, key_len, message, message_len, digest) != 0) {
            fprintf(out, "Ошибка вычисления HMAC.\n");
            return 1;
        }
    } else {
        sha256_compute(message, message_len, digest);
    }
    if (digest_to_hex(digest, hex) != 0) {
        fprintf(out, "Ошибка преобразования в hex.\n");
        return 1;
    }

    fprintf(out, "%s (%zu байт)\n",
            use_hmac ? "HMAC-SHA256" : "SHA-256", message_len);
    fprintf(out, "Результат: %s\n", hex);
    if (use_hmac) {
        fprintf(out, "Проверка ключа: %s\n",
                key_len == 0u ? "пустой ключ" : "ключ принят");
    }
    return 0;
}

static void usage(const char *program)
{
    printf("Использование: %s [опции]\n", program);
    printf("  -m, --message <строка>        сообщение для хеширования\n");
    printf("  -M, --message-file <файл>     прочитать сообщение из файла\n");
    printf("  -H, --hmac                    вычислить HMAC-SHA256\n");
    printf("  -k, --hmac-key <строка>       ключ HMAC (строка)\n");
    printf("  -K, --hmac-key-file <файл>    прочитать ключ HMAC из файла\n");
    printf("  -o, --out <файл>              записать результат в файл\n");
    printf("  -h, --help                    показать эту справку\n");
}

static int run_cli(int argc, char **argv)
{
    const char *message_text = NULL;
    const char *message_file = NULL;
    const char *key_text = NULL;
    const char *key_file = NULL;
    const char *out_path = NULL;
    int use_hmac = 0;
    uint8_t *message = NULL;
    uint8_t *key = NULL;
    size_t message_len = 0u;
    size_t key_len = 0u;
    FILE *out = stdout;
    int result = 1;
    int i;

    for (i = 1; i < argc; ++i) {
        if ((strcmp(argv[i], "-m") == 0 ||
             strcmp(argv[i], "--message") == 0) && i + 1 < argc) {
            message_text = argv[++i];
        } else if ((strcmp(argv[i], "-M") == 0 ||
                    strcmp(argv[i], "--message-file") == 0) && i + 1 < argc) {
            message_file = argv[++i];
        } else if (strcmp(argv[i], "-H") == 0 ||
                   strcmp(argv[i], "--hmac") == 0) {
            use_hmac = 1;
        } else if ((strcmp(argv[i], "-k") == 0 ||
                    strcmp(argv[i], "--hmac-key") == 0) && i + 1 < argc) {
            key_text = argv[++i];
        } else if ((strcmp(argv[i], "-K") == 0 ||
                    strcmp(argv[i], "--hmac-key-file") == 0) && i + 1 < argc) {
            key_file = argv[++i];
        } else if ((strcmp(argv[i], "-o") == 0 ||
                    strcmp(argv[i], "--out") == 0) && i + 1 < argc) {
            out_path = argv[++i];
        } else if (strcmp(argv[i], "-h") == 0 ||
                   strcmp(argv[i], "--help") == 0) {
            usage(argv[0]);
            return 0;
        } else {
            fprintf(stderr, "Неизвестный аргумент: %s\n", argv[i]);
            return 1;
        }
    }

    if (message_text != NULL && message_file != NULL) {
        fputs("Нельзя одновременно задавать --message и --message-file.\n",
              stderr);
        return 1;
    }
    if (key_text != NULL && key_file != NULL) {
        fputs("Нельзя одновременно задавать --hmac-key и --hmac-key-file.\n",
              stderr);
        return 1;
    }
    if (use_hmac && key_text == NULL && key_file == NULL) {
        fputs("Для HMAC требуется ключ (--hmac-key или --hmac-key-file).\n",
              stderr);
        return 1;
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
        static const uint8_t default_message[] = "hello world";
        message_len = sizeof(default_message) - 1u;
        message = malloc(message_len);
        if (message == NULL) {
            return 1;
        }
        memcpy(message, default_message, message_len);
    }

    if (key_file != NULL) {
        key = read_file(key_file, &key_len);
        if (key == NULL) {
            goto cleanup;
        }
    } else if (key_text != NULL) {
        key_len = strlen(key_text);
        key = malloc(key_len + 1u);
        if (key == NULL) {
            goto cleanup;
        }
        memcpy(key, key_text, key_len + 1u);
    }

    if (out_path != NULL) {
        out = fopen(out_path, "w");
        if (out == NULL) {
            perror("Не удалось открыть выходной файл");
            goto cleanup;
        }
    }
    result = run_case(message, message_len, key, key_len, use_hmac, out);
    if (out != stdout) {
        fclose(out);
    }

cleanup:
    free(message);
    free(key);
    return result;
}

int main(int argc, char **argv)
{
    if (!sha256_library_ready()) {
        fputs("Библиотека SHA-256 недоступна.\n", stderr);
        return 1;
    }
    if (argc > 1) {
        return run_cli(argc, argv);
    }

    printf("Библиотека SHA-256 (FIPS PUB 180-4)\n\n");
    if (demo_vectors() != 0 ||
        demo_streaming() != 0 ||
        demo_hmac() != 0) {
        return 1;
    }
    printf("Все проверки пройдены.\n");
    return 0;
}
