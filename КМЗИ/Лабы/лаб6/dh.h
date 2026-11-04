#ifndef DH_H
#define DH_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

/* Зависит от реализации длинной арифметики (ЛР2) */
#include "bigmath.h"

/* Учебная реализация использует фиксированную 5-битную группу и детерминированные
   приватные показатели; не применять для защиты данных. */

/* --- Типы ключей / параметров DH --- */

/* Параметры учебной группы p=23, g=2. */
typedef struct {
    BigInt *p;
    BigInt *g;
    size_t bitlen;/* длина p в битах (удобство) */
} DH_Params;

/* Детерминированный учебный приватный показатель. */
typedef struct {
    BigInt *x;
    size_t bitlen;
} DH_PrivateKey;

/* Публичный ключ (отправляемая сторонами величина A=g^x mod p) */
typedef struct {
    BigInt *Y;    /* публичное значение (A или B) */
} DH_PublicKey;


/* --- Основные функции (интерфейс задания) --- */

/*
 * dh_generate_prime:
 *   Возвращает фиксированные параметры p=23, g=2 и принимает только bits=5.
 *   safe_prime оставлен для совместимости API; случайной генерации нет.
 *   - params_out: при успехе возвращает указатель на выделенную структуру DH_Params (caller free через dh_params_free).
 *   Возвращает 0 при успехе, <0 при ошибке.
 *
 * Результат предназначен только для учебных вычислений.
 */
int dh_generate_prime(DH_Params **params_out, size_t bits, bool safe_prime);

/*
 * dh_compute_public_key:
 *   Вычисляет публичный ключ Y = g^x mod p.
 *   - params: указатель на DH_Params (p, g)
 *   - priv:   указатель на DH_PrivateKey (секрет x)
 *   Возвращает выделенный DH_PublicKey* (caller должен вызвать dh_public_free) или NULL при ошибке.
 */
DH_PublicKey *dh_compute_public_key(const DH_Params *params, const DH_PrivateKey *priv);

/*
 * dh_compute_shared_secret:
 *   Вычисляет общий секрет s = Y_other^x mod p (shared = other_pub^priv mod p).
 *   - params: сведения о группе (p, g)
 *   - priv:   закрытый ключ стороны (x)
 *   - other_pub: публичный ключ другой стороны (Y)
 *   Возвращает BigInt* = s (caller освобождает через bigint_free), либо NULL при ошибке.
 *
 * Замечание: возвращаемое значение — число 0..p-1. Для последующего использования в симметричном шифровании
 * рекомендуется привести его к симметрическому ключу через KDF (см. dh_derive_key ниже).
 */
BigInt *dh_compute_shared_secret(const DH_Params *params,
                                 const DH_PrivateKey *priv,
                                 const DH_PublicKey *other_pub);


/* --- Вспомогательные/полезные функции --- */

/* Создаёт детерминированный учебный ключ x=3. */
DH_PrivateKey *dh_generate_private_key(const DH_Params *params);

/* Освободить структуры */
void dh_params_free(DH_Params *params);
void dh_private_free(DH_PrivateKey *priv);
void dh_public_free(DH_PublicKey *pub);

/* Учебное преобразование секрета в байты; не является стандартным KDF.
   - s: общий секрет (BigInt)
   - out: буфер для ключа
   - out_len: число байт требуемого симметричного ключа (например 16/24/32)
   Возвращает 0 при успехе, <0 при ошибке.
   Не применять для выработки ключей в реальном протоколе. */
int dh_derive_key(const BigInt *s, uint8_t *out, size_t out_len);

/* Утилита: конвертация общего секрета в фиксированное big-endian представление байтов (для KDF).
   Возвращает буфер (malloc) и его длину через out_len. Caller free(). */
uint8_t *dh_shared_secret_to_bytes(const BigInt *s, size_t *out_len);


/* --- Демонстрационные / вспомогательные сценарии --- */

/* Учебный консольный сценарий; сообщения передаются как строки печати,
   а не шифруются. Возвращает 0 при вычислительном успехе. */
int dh_demo_console(size_t bits, bool safe_prime, const char *alice_msg, const char *bob_msg);


#endif /* DH_H */
