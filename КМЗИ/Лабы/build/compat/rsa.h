#ifndef RSA_H
#define RSA_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#include "bigmath.h"

#define RSA_DEFAULT_E 17u

typedef struct {
    BigInt *n;
    BigInt *e;
    size_t bitlen;
} RSA_PublicKey;

typedef struct {
    BigInt *n;
    BigInt *d;
    BigInt *p;
    BigInt *q;
    BigInt *dp;
    BigInt *dq;
    BigInt *qinv;
    size_t bitlen;
} RSA_PrivateKey;

int rsa_generate_keys(RSA_PublicKey **pub_out, RSA_PrivateKey **priv_out,
                      size_t bits, uint32_t e_value);
void rsa_free_public(RSA_PublicKey *pub);
void rsa_free_private(RSA_PrivateKey *priv);
BigInt *rsa_encrypt(const BigInt *m, const RSA_PublicKey *pub);
BigInt *rsa_decrypt(const BigInt *c, const RSA_PrivateKey *priv);
BigInt *rsa_str_to_number(const uint8_t *str, size_t len);
uint8_t *rsa_number_to_str(const BigInt *m, size_t *out_len);
bool rsa_check_keypair(const RSA_PublicKey *pub, const RSA_PrivateKey *priv);

#endif
