#ifndef DH_H
#define DH_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

/* Длинная арифметика из ЛР2: mod_exp, mul_naive, mod_naive. */
#include "bigmath.h"

/* Учебная реализация протокола Диффи–Хеллмана над простым полем.
 * Параметры группы генерируются как безопасное простое p = 2q + 1;
 * размер по умолчанию — 128 бит, что достаточно для демонстрации и
 * не обеспечивает криптографической стойкости. */

/* Параметры группы: модуль p, генератор g и порядок подгруппы q. */
typedef struct {
    BigInt *p;      /* безопасное простое p = 2q + 1 */
    BigInt *g;      /* первообразный корень по модулю p */
    BigInt *q;      /* q = (p - 1) / 2, простое */
    size_t bitlen;  /* длина p в битах */
} DH_Params;

/* Закрытый ключ стороны: случайный показатель x из [2, q - 1]. */
typedef struct {
    BigInt *x;
    size_t bitlen;
} DH_PrivateKey;

/* Публичный ключ стороны: Y = g^x mod p. */
typedef struct {
    BigInt *Y;
} DH_PublicKey;

/*
 * dh_generate_prime:
 *   Генерирует безопасное простое p = 2q + 1 заданной битовой длины и
 *   подбирает первообразный корень g. Параметр safe_prime оставлен для
 *   совместимости: безопасное простое генерируется всегда, поскольку
 *   только для него порядок подгруппы известен без факторизации p - 1.
 *   Возвращает 0 при успехе, -1 при ошибке.
 */
int dh_generate_prime(DH_Params **params_out, size_t bits, bool safe_prime);

/* Случайный закрытый ключ x из [2, q - 1]. */
DH_PrivateKey *dh_generate_private_key(const DH_Params *params);

/* Y = g^x mod p. */
DH_PublicKey *dh_compute_public_key(const DH_Params *params,
                                    const DH_PrivateKey *priv);

/* K = Y_other^x mod p с проверкой диапазона и подгруппы. */
BigInt *dh_compute_shared_secret(const DH_Params *params,
                                 const DH_PrivateKey *priv,
                                 const DH_PublicKey *other_pub);

/* KDF на основе SHA-256: ключ выводится из общего секрета и счётчика. */
int dh_derive_key(const BigInt *s, uint8_t *out, size_t out_len);

/* Представление секрета в виде байтов big-endian (для KDF и печати). */
uint8_t *dh_shared_secret_to_bytes(const BigInt *s, size_t *out_len);

void dh_params_free(DH_Params *params);
void dh_private_free(DH_PrivateKey *priv);
void dh_public_free(DH_PublicKey *pub);

#endif /* DH_H */
