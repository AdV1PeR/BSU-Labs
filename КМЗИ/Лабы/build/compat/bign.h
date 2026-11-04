#ifndef BIGN_H
#define BIGN_H

#include <stddef.h>
#include <stdint.h>

#include "bigmath.h"

#define BIGN_SUCCESS 0
#define BIGN_ERROR 1

typedef struct {
    BigInt x;
    BigInt y;
    int infinite;
} ECPoint;

typedef struct {
    BigInt p;
    BigInt a;
    BigInt b;
    ECPoint G;
    BigInt q;
} CurveParams;

typedef struct {
    BigInt x;
} PrivateKey;

typedef struct {
    ECPoint Y;
} PublicKey;

typedef struct {
    BigInt r;
    BigInt s;
} Signature;

void bign_curve_init(CurveParams *curve);
int bign_generate_keypair(const CurveParams *curve, PrivateKey *sk, PublicKey *pk);
int bign_sign(const CurveParams *curve,
              const PrivateKey *sk,
              const uint8_t *message, size_t message_len,
              Signature *sig);
int bign_verify(const CurveParams *curve,
                const PublicKey *pk,
                const uint8_t *message, size_t message_len,
                const Signature *sig);
size_t bign_privkey_to_bytes(const PrivateKey *sk, uint8_t *out, size_t out_len);
size_t bign_pubkey_to_bytes(const PublicKey *pk, uint8_t *out, size_t out_len);
size_t bign_signature_to_bytes(const Signature *sig, uint8_t *out, size_t out_len);
int bign_privkey_from_bytes(const uint8_t *in, size_t in_len, PrivateKey *sk);
int bign_pubkey_from_bytes(const uint8_t *in, size_t in_len, PublicKey *pk);
int bign_signature_from_bytes(const uint8_t *in, size_t in_len, Signature *sig);
/* Учебное кодирование: private key — 1 byte, public point — 2 bytes (x,y),
   signature — 2 bytes (r,s); эти форматы не совместимы со стандартом BIGN. */
void bign_bigint_free(BigInt *a);
void bign_ecpoint_free(ECPoint *P);

#endif
