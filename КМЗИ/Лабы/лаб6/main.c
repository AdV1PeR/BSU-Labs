/*
 * Демонстрация протокола Диффи–Хеллмана и защищённого канала на BELT.
 *
 * Сценарий:
 *   1) генерируются параметры группы p = 2q + 1 и первообразный корень g;
 *   2) Алиса и Боб выбирают случайные закрытые показатели a и b;
 *   3) вычисляются открытые ключи A = g^a mod p и B = g^b mod p;
 *   4) обе стороны независимо получают общий секрет K;
 *   5) из K выводится 256-битный ключ BELT;
 *   6) Алиса шифрует сообщение Бобу, Боб проверяет имитовставку и расшифровывает;
 *   7) Боб отправляет ответ, Алиса проверяет имитовставку и расшифровывает;
 *   8) демонстрируется отказ при изменении имитовставки.
 */

#include "dh.h"
#include "belt.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DH_DEFAULT_BITS 128u
#define CHANNEL_KEY_SIZE 32u

static int print_bigint(const char *label, const BigInt *value)
{
    char *hex;
    if (value == NULL) {
        fprintf(stderr, "Не удалось получить %s\n", label);
        return -1;
    }
    hex = bigint_to_hex(value);
    if (hex == NULL) {
        fprintf(stderr, "Не удалось отформатировать %s\n", label);
        return -1;
    }
    printf("%s%s\n", label, hex);
    free(hex);
    return 0;
}

static void print_hex(const char *label, const uint8_t *data, size_t len)
{
    size_t i;
    printf("%s", label);
    for (i = 0u; i < len; ++i) {
        printf("%02x", data[i]);
    }
    printf("\n");
}

static int send_message(const char *from, const char *to,
                        const char *text, const uint8_t key[CHANNEL_KEY_SIZE],
                        const uint8_t iv[BELT_BLOCK_SIZE])
{
    size_t cipher_len = 0u;
    uint8_t *cipher;
    uint8_t mac[BELT_MAC_SIZE];
    uint8_t *plain;
    size_t plain_len = 0u;
    int rc = 0;

    printf("\n%s отправляет сообщение %s:\n", from, to);
    printf("  открытый текст: %s\n", text);
    cipher = belt_encrypt_cbc_alloc((const uint8_t *)text, strlen(text),
                                    key, iv, &cipher_len);
    if (cipher == NULL) {
        fprintf(stderr, "Ошибка шифрования BELT\n");
        return -1;
    }
    if (belt_mac(cipher, cipher_len, key, mac) != 0) {
        fprintf(stderr, "Ошибка вычисления имитовставки\n");
        free(cipher);
        return -1;
    }
    print_hex("  шифртекст: ", cipher, cipher_len);
    print_hex("  имитовставка: ", mac, sizeof(mac));

    /* Получатель проверяет имитовставку до расшифрования. */
    {
        uint8_t check[BELT_MAC_SIZE];
        if (belt_mac(cipher, cipher_len, key, check) != 0 ||
            memcmp(check, mac, sizeof(mac)) != 0) {
            fprintf(stderr, "Имитовставка не совпала, сообщение отклонено\n");
            free(cipher);
            return -1;
        }
    }
    plain = (uint8_t *)malloc(cipher_len + BELT_BLOCK_SIZE);
    if (plain == NULL) {
        free(cipher);
        return -1;
    }
    if (belt_decrypt_cbc(cipher, cipher_len, key, iv, plain, &plain_len) != 0) {
        fprintf(stderr, "Ошибка расшифрования BELT\n");
        free(plain);
        free(cipher);
        return -1;
    }
    plain[plain_len] = 0u;
    printf("  %s расшифровал: %.*s\n", to, (int)plain_len, plain);
    if (plain_len != strlen(text) || memcmp(plain, text, plain_len) != 0) {
        fprintf(stderr, "Расшифрованный текст не совпал с исходным\n");
        rc = -1;
    }

    /* Демонстрация целостности: изменение шифртекста ломает имитовставку. */
    if (rc == 0) {
        uint8_t tampered[BELT_MAC_SIZE];
        cipher[0] ^= 0x01u;
        if (belt_mac(cipher, cipher_len, key, tampered) != 0 ||
            memcmp(tampered, mac, sizeof(mac)) != 0) {
            printf("  изменённый шифртекст отклонён по имитовставке\n");
        } else {
            fprintf(stderr, "Изменение шифртекста не обнаружено\n");
            rc = -1;
        }
        cipher[0] ^= 0x01u;
    }
    free(plain);
    free(cipher);
    return rc;
}

static void usage(const char *program)
{
    printf("Использование: %s [опции]\n", program);
    printf("  -b, --bits <число>  размер модуля p (32..256, по умолчанию %u)\n",
           DH_DEFAULT_BITS);
    printf("  -h, --help          показать эту справку\n");
}

int main(int argc, char **argv)
{
    size_t bits = DH_DEFAULT_BITS;
    DH_Params *params = NULL;
    DH_PrivateKey *alice_priv = NULL;
    DH_PrivateKey *bob_priv = NULL;
    DH_PublicKey *alice_pub = NULL;
    DH_PublicKey *bob_pub = NULL;
    BigInt *alice_secret = NULL;
    BigInt *bob_secret = NULL;
    uint8_t alice_key[CHANNEL_KEY_SIZE];
    uint8_t bob_key[CHANNEL_KEY_SIZE];
    uint8_t iv[BELT_BLOCK_SIZE] = {0};
    int rc = 0;
    int i;

    for (i = 1; i < argc; ++i) {
        if ((strcmp(argv[i], "-b") == 0 || strcmp(argv[i], "--bits") == 0) &&
            i + 1 < argc) {
            bits = (size_t)strtoul(argv[++i], NULL, 10);
        } else if (strcmp(argv[i], "-h") == 0 ||
                   strcmp(argv[i], "--help") == 0) {
            usage(argv[0]);
            return 0;
        } else {
            fprintf(stderr, "Неизвестный аргумент: %s\n", argv[i]);
            return 1;
        }
    }

    printf("Протокол Диффи–Хеллмана (учебная реализация)\n");
    printf("Генерация безопасного простого p = 2q + 1, размер %zu бит...\n",
           bits);
    if (dh_generate_prime(&params, bits, true) != 0) {
        fprintf(stderr, "Не удалось сгенерировать параметры группы\n");
        return 1;
    }
    alice_priv = dh_generate_private_key(params);
    bob_priv = dh_generate_private_key(params);
    if (alice_priv == NULL || bob_priv == NULL) {
        fprintf(stderr, "Не удалось сгенерировать закрытые ключи\n");
        rc = 1;
        goto cleanup;
    }
    alice_pub = dh_compute_public_key(params, alice_priv);
    bob_pub = dh_compute_public_key(params, bob_priv);
    if (alice_pub == NULL || bob_pub == NULL) {
        fprintf(stderr, "Не удалось вычислить открытые ключи\n");
        rc = 1;
        goto cleanup;
    }
    alice_secret = dh_compute_shared_secret(params, alice_priv, bob_pub);
    bob_secret = dh_compute_shared_secret(params, bob_priv, alice_pub);
    if (alice_secret == NULL || bob_secret == NULL) {
        fprintf(stderr, "Не удалось вычислить общий секрет\n");
        rc = 1;
        goto cleanup;
    }
    if (bigint_cmp(alice_secret, bob_secret) != 0) {
        fprintf(stderr, "Общие секреты не совпали\n");
        rc = 1;
        goto cleanup;
    }

    puts("\nПараметры группы:");
    if (print_bigint("  p = ", params->p) != 0 ||
        print_bigint("  q = ", params->q) != 0 ||
        print_bigint("  g = ", params->g) != 0) {
        rc = 1;
        goto cleanup;
    }
    puts("\nЗакрытые ключи сторон:");
    if (print_bigint("  a (Алиса) = ", alice_priv->x) != 0 ||
        print_bigint("  b (Боб)   = ", bob_priv->x) != 0) {
        rc = 1;
        goto cleanup;
    }
    puts("\nОткрытые ключи сторон:");
    if (print_bigint("  A = g^a mod p = ", alice_pub->Y) != 0 ||
        print_bigint("  B = g^b mod p = ", bob_pub->Y) != 0) {
        rc = 1;
        goto cleanup;
    }
    puts("\nОбщий секрет:");
    if (print_bigint("  K (Алиса) = ", alice_secret) != 0 ||
        print_bigint("  K (Боб)   = ", bob_secret) != 0) {
        rc = 1;
        goto cleanup;
    }
    printf("  секреты совпали\n");

    if (dh_derive_key(alice_secret, alice_key, sizeof(alice_key)) != 0 ||
        dh_derive_key(bob_secret, bob_key, sizeof(bob_key)) != 0) {
        fprintf(stderr, "Ошибка выработки ключа BELT\n");
        rc = 1;
        goto cleanup;
    }
    puts("\nКлюч симметричного шифрования BELT:");
    print_hex("  K_A = ", alice_key, sizeof(alice_key));
    print_hex("  K_B = ", bob_key, sizeof(bob_key));
    if (memcmp(alice_key, bob_key, sizeof(alice_key)) != 0) {
        fprintf(stderr, "Ключи сторон не совпали\n");
        rc = 1;
        goto cleanup;
    }

    if (send_message("Алиса", "Боб",
                     "Привет, Боб! Ключ установлен.",
                     bob_key, iv) != 0) {
        rc = 1;
        goto cleanup;
    }
    if (send_message("Боб", "Алиса",
                     "Привет, Алиса! Сообщение получено.",
                     alice_key, iv) != 0) {
        rc = 1;
        goto cleanup;
    }
    puts("\nОбмен завершён успешно.");

cleanup:
    memset(alice_key, 0, sizeof(alice_key));
    memset(bob_key, 0, sizeof(bob_key));
    bigint_free(alice_secret);
    bigint_free(bob_secret);
    dh_private_free(alice_priv);
    dh_private_free(bob_priv);
    dh_public_free(alice_pub);
    dh_public_free(bob_pub);
    dh_params_free(params);
    return rc;
}
