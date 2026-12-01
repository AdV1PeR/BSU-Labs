/*
 * Демонстрация криптосистемы RSA:
 *   1) генерация ключей (простые числа, тест Миллера–Рабина, расширенный Евклид);
 *   2) шифрование и дешифрование текстового сообщения;
 *   3) проверка тождества (m^e)^d mod n = m;
 *   4) режим командной строки с вводом сообщения из строки или файла.
 */

#include "rsa.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RSA_DEMO_BITS 256u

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

/* Полный цикл: ключи, шифрование, дешифрование, проверка. */
static int rsa_demo(const uint8_t *message, size_t message_len, size_t bits,
                    uint32_t e_value, FILE *out)
{
    RSA_PublicKey *pub = NULL;
    RSA_PrivateKey *priv = NULL;
    BigInt *m = NULL;
    BigInt *c = NULL;
    BigInt *restored = NULL;
    uint8_t *decoded = NULL;
    size_t decoded_len = 0u;
    int result = 1;

    printf("Генерация ключей RSA, размер модуля %zu бит...\n", bits);
    if (rsa_generate_keys(&pub, &priv, bits, e_value) != 0) {
        fprintf(out, "Не удалось сгенерировать ключи.\n");
        goto cleanup;
    }
    m = rsa_str_to_number(message, message_len);
    if (m == NULL) {
        fprintf(out, "Не удалось преобразовать сообщение в число.\n");
        goto cleanup;
    }
    if (bigint_cmp(m, pub->n) >= 0) {
        fprintf(out, "Сообщение длиннее модуля: выберите больший размер ключа.\n");
        goto cleanup;
    }
    c = rsa_encrypt(m, pub);
    restored = c == NULL ? NULL : rsa_decrypt(c, priv);
    if (c == NULL || restored == NULL) {
        fprintf(out, "Ошибка шифрования или дешифрования.\n");
        goto cleanup;
    }
    decoded = rsa_number_to_str(restored, &decoded_len);
    if (decoded == NULL || decoded_len != message_len ||
        memcmp(decoded, message, message_len) != 0) {
        fprintf(out, "Расшифрованное сообщение не совпало с исходным.\n");
        goto cleanup;
    }

    fprintf(out, "Параметры ключа:\n");
    fprintf(out, "  размер модуля : %zu бит\n", pub->bitlen);
    if (priv->p != NULL && priv->q != NULL) {
        char *p_hex = bigint_to_hex(priv->p);
        char *q_hex = bigint_to_hex(priv->q);
        fprintf(out, "  p             : %s\n", p_hex ? p_hex : "?");
        fprintf(out, "  q             : %s\n", q_hex ? q_hex : "?");
        free(p_hex);
        free(q_hex);
    }
    {
        char *n_hex = bigint_to_hex(pub->n);
        char *e_hex = bigint_to_hex(pub->e);
        char *d_hex = bigint_to_hex(priv->d);
        fprintf(out, "  n = p*q       : %s\n", n_hex ? n_hex : "?");
        fprintf(out, "  e             : %s\n", e_hex ? e_hex : "?");
        fprintf(out, "  d             : %s\n", d_hex ? d_hex : "?");
        free(n_hex);
        free(e_hex);
        free(d_hex);
    }

    fprintf(out, "\nСообщение (%zu байт): %.*s\n", message_len,
            (int)message_len, (const char *)message);
    {
        char *m_hex = bigint_to_hex(m);
        char *c_hex = bigint_to_hex(c);
        char *r_hex = bigint_to_hex(restored);
        fprintf(out, "  m (число)   : %s\n", m_hex ? m_hex : "?");
        fprintf(out, "  c = m^e    : %s\n", c_hex ? c_hex : "?");
        fprintf(out, "  m' = c^d   : %s\n", r_hex ? r_hex : "?");
        free(m_hex);
        free(c_hex);
        free(r_hex);
    }
    if (!rsa_check_keypair(pub, priv)) {
        fprintf(out, "Проверка пары ключей не пройдена.\n");
        goto cleanup;
    }
    fprintf(out, "Восстановленный текст (%zu байт): %.*s\n", decoded_len,
            (int)decoded_len, decoded);
    fprintf(out, "Тождество (m^e)^d mod n = m: выполняется\n");
    fprintf(out, "Проверка пары ключей: пройдена\n");
    result = 0;

cleanup:
    free(decoded);
    bigint_free(m);
    bigint_free(c);
    bigint_free(restored);
    rsa_free_public(pub);
    rsa_free_private(priv);
    return result;
}

static void usage(const char *program)
{
    printf("Использование: %s [опции]\n", program);
    printf("  -m, --message <строка>      сообщение для шифрования\n");
    printf("  -M, --message-file <файл>   прочитать сообщение из файла\n");
    printf("  -b, --bits <число>          размер модуля (32..2048, по умолчанию %u)\n",
           RSA_DEMO_BITS);
    printf("  -e, --exponent <число>      открытая экспонента (по умолчанию %u)\n",
           RSA_DEFAULT_E);
    printf("  -o, --out <файл>            записать результат в файл\n");
    printf("  -h, --help                  показать эту справку\n");
}

static int run_cli(int argc, char **argv)
{
    const char *message_text = NULL;
    const char *message_file = NULL;
    const char *out_path = NULL;
    size_t bits = RSA_DEMO_BITS;
    uint32_t e_value = RSA_DEFAULT_E;
    uint8_t *message = NULL;
    size_t message_len = 0u;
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
        } else if ((strcmp(argv[i], "-b") == 0 ||
                    strcmp(argv[i], "--bits") == 0) && i + 1 < argc) {
            bits = (size_t)strtoul(argv[++i], NULL, 10);
        } else if ((strcmp(argv[i], "-e") == 0 ||
                    strcmp(argv[i], "--exponent") == 0) && i + 1 < argc) {
            e_value = (uint32_t)strtoul(argv[++i], NULL, 10);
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
        static const uint8_t default_message[] = "RSA test";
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
    result = rsa_demo(message, message_len, bits, e_value, out);
    if (out != stdout) {
        fclose(out);
    }

cleanup:
    free(message);
    return result;
}

int main(int argc, char **argv)
{
    if (argc > 1) {
        return run_cli(argc, argv);
    }
    printf("Криптосистема RSA (учебная реализация)\n\n");
    if (rsa_demo((const uint8_t *)"hello world", 11u, RSA_DEMO_BITS,
                 RSA_DEFAULT_E, stdout) != 0) {
        return 1;
    }
    return 0;
}
