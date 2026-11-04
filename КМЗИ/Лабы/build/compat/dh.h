#ifndef DH_H
#define DH_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#include "bigmath.h"

typedef struct {
    BigInt *p;
    BigInt *g;
    size_t bitlen;
} DH_Params;

typedef struct {
    BigInt *x;
    size_t bitlen;
} DH_PrivateKey;

typedef struct {
    BigInt *Y;
} DH_PublicKey;

int dh_generate_prime(DH_Params **params_out, size_t bits, bool safe_prime);
DH_PublicKey *dh_compute_public_key(const DH_Params *params, const DH_PrivateKey *priv);
BigInt *dh_compute_shared_secret(const DH_Params *params,
                                const DH_PrivateKey *priv,
                                const DH_PublicKey *other_pub);
DH_PrivateKey *dh_generate_private_key(const DH_Params *params);
void dh_params_free(DH_Params *params);
void dh_private_free(DH_PrivateKey *priv);
void dh_public_free(DH_PublicKey *pub);
int dh_derive_key(const BigInt *s, uint8_t *out, size_t out_len);
uint8_t *dh_shared_secret_to_bytes(const BigInt *s, size_t *out_len);
int dh_demo_console(size_t bits, bool safe_prime, const char *alice_msg, const char *bob_msg);

#endif
