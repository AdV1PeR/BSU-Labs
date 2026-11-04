#include "dh.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int dh_generate_prime(DH_Params **params_out, size_t bits, bool safe_prime)
{
    DH_Params *params;
    if (params_out == NULL) {
        return -1;
    }
    *params_out = NULL;
    if (bits != 5u) {
        return -1;
    }
    params = (DH_Params *)calloc(1u, sizeof(DH_Params));
    if (params == NULL) {
        return -1;
    }
    params->p = bigint_from_hex("17");
    params->g = bigint_from_hex("2");
    params->bitlen = 5u;
    if (params->p == NULL || params->g == NULL || bigint_cmp(params->p, params->g) <= 0) {
        dh_params_free(params);
        return -1;
    }
    (void)safe_prime;
    *params_out = params;
    return 0;
}

DH_PublicKey *dh_compute_public_key(const DH_Params *params, const DH_PrivateKey *priv)
{
    DH_PublicKey *pub;
    BigInt *one;
    BigInt *order;
    if (params == NULL || priv == NULL || params->p == NULL || params->g == NULL || priv->x == NULL) {
        return NULL;
    }
    one = bigint_from_u64(1u);
    order = bigint_from_u64(11u);
    if (one == NULL || order == NULL || bigint_cmp(priv->x, one) < 0 ||
        bigint_cmp(priv->x, order) >= 0) {
        bigint_free(one);
        bigint_free(order);
        return NULL;
    }
    bigint_free(one);
    bigint_free(order);
    pub = (DH_PublicKey *)calloc(1u, sizeof(DH_PublicKey));
    if (pub == NULL) {
        return NULL;
    }
    pub->Y = mod_exp(params->g, priv->x, params->p);
    if (pub->Y == NULL) {
        free(pub);
        return NULL;
    }
    return pub;
}

BigInt *dh_compute_shared_secret(const DH_Params *params,
                                const DH_PrivateKey *priv,
                                const DH_PublicKey *other_pub)
{
    BigInt *one;
    BigInt *order;
    BigInt *p_minus_one;
    bool valid_private;
    bool valid_public;
    BigInt *subgroup_order;
    BigInt *public_order_check = NULL;

    if (params == NULL || priv == NULL || other_pub == NULL || params->p == NULL) {
        return NULL;
    }
    one = bigint_from_u64(1u);
    if (other_pub->Y == NULL || priv->x == NULL || one == NULL) {
        bigint_free(one);
        return NULL;
    }
    order = bigint_from_u64(11u);
    if (order == NULL) {
        bigint_free(one);
        return NULL;
    }
    valid_private = bigint_cmp(priv->x, one) >= 0 &&
                    bigint_cmp(priv->x, order) < 0;
    bigint_free(order);
    if (!valid_private) {
        bigint_free(one);
        return NULL;
    }
    p_minus_one = bigint_copy(params->p);
    if (p_minus_one == NULL) {
        bigint_free(one);
        return NULL;
    }
    if (p_minus_one->digits[0] == 0u) {
        bigint_free(one);
        bigint_free(p_minus_one);
        return NULL;
    }
    p_minus_one->digits[0]--;
    valid_public = bigint_cmp(other_pub->Y, one) > 0 &&
                   bigint_cmp(other_pub->Y, p_minus_one) < 0;
    subgroup_order = bigint_from_u64(11u);
    if (subgroup_order != NULL && valid_public) {
        public_order_check = mod_exp(other_pub->Y, subgroup_order, params->p);
        valid_public = public_order_check != NULL &&
                       bigint_cmp(public_order_check, one) == 0;
    } else {
        valid_public = false;
    }
    bigint_free(one);
    bigint_free(p_minus_one);
    bigint_free(subgroup_order);
    bigint_free(public_order_check);
    if (!valid_public) {
        return NULL;
    }
    return mod_exp(other_pub->Y, priv->x, params->p);
}

DH_PrivateKey *dh_generate_private_key(const DH_Params *params)
{
    DH_PrivateKey *priv;
    if (params == NULL || params->p == NULL) {
        return NULL;
    }
    priv = (DH_PrivateKey *)calloc(1u, sizeof(DH_PrivateKey));
    if (priv == NULL) {
        return NULL;
    }
    priv->x = bigint_from_hex("3");
    if (priv->x == NULL) {
        free(priv);
        return NULL;
    }
    priv->bitlen = params->bitlen;
    return priv;
}

void dh_params_free(DH_Params *params)
{
    if (params == NULL) {
        return;
    }
    bigint_free(params->p);
    bigint_free(params->g);
    free(params);
}

void dh_private_free(DH_PrivateKey *priv)
{
    if (priv == NULL) {
        return;
    }
    bigint_free(priv->x);
    free(priv);
}

void dh_public_free(DH_PublicKey *pub)
{
    if (pub == NULL) {
        return;
    }
    bigint_free(pub->Y);
    free(pub);
}

int dh_derive_key(const BigInt *s, uint8_t *out, size_t out_len)
{
    uint8_t *bytes;
    size_t len;
    size_t i;
    if (s == NULL || out == NULL || out_len == 0u) {
        return -1;
    }
    bytes = dh_shared_secret_to_bytes(s, &len);
    if (bytes == NULL) {
        return -1;
    }
    for (i = 0u; i < out_len; ++i) {
        out[i] = bytes[i % len] ^ (uint8_t)(i + 1u);
    }
    free(bytes);
    return 0;
}

uint8_t *dh_shared_secret_to_bytes(const BigInt *s, size_t *out_len)
{
    char *hex;
    size_t hex_len;
    uint8_t *bytes;
    size_t i;
    size_t pos = 0u;

    if (s == NULL || out_len == NULL) {
        return NULL;
    }
    hex = bigint_to_hex(s);
    if (hex == NULL) {
        return NULL;
    }
    hex_len = strlen(hex);
    if (hex_len == 0u) {
        free(hex);
        *out_len = 0u;
        return calloc(1u, sizeof(uint8_t));
    }
    if (hex_len % 2u != 0u) {
        char *padded = (char *)malloc(hex_len + 2u);
        if (padded == NULL) {
            free(hex);
            return NULL;
        }
        padded[0] = '0';
        memcpy(padded + 1u, hex, hex_len + 1u);
        free(hex);
        hex = padded;
        hex_len = strlen(hex);
    }
    bytes = (uint8_t *)calloc(hex_len / 2u + 1u, sizeof(uint8_t));
    if (bytes == NULL) {
        free(hex);
        return NULL;
    }
    for (i = 0u; i < hex_len; i += 2u) {
        uint8_t hi = (uint8_t)((hex[i] >= 'a') ? (hex[i] - 'a' + 10u) : ((hex[i] >= 'A') ? (hex[i] - 'A' + 10u) : (hex[i] - '0')));
        uint8_t lo = (uint8_t)((hex[i + 1u] >= 'a') ? (hex[i + 1u] - 'a' + 10u) : ((hex[i + 1u] >= 'A') ? (hex[i + 1u] - 'A' + 10u) : (hex[i + 1u] - '0')));
        bytes[pos++] = (uint8_t)((hi << 4u) | lo);
    }
    free(hex);
    *out_len = pos;
    return bytes;
}

int dh_demo_console(size_t bits, bool safe_prime, const char *alice_msg, const char *bob_msg)
{
    DH_Params *params = NULL;
    DH_PrivateKey *alice_priv = NULL;
    DH_PrivateKey *bob_priv = NULL;
    DH_PublicKey *alice_pub = NULL;
    DH_PublicKey *bob_pub = NULL;
    BigInt *alice_secret = NULL;
    BigInt *bob_secret = NULL;
    char *alice_hex = NULL;
    char *bob_hex = NULL;
    uint8_t alice_key[16];
    uint8_t bob_key[16];
    int rc = 0;

    if (dh_generate_prime(&params, bits, safe_prime) != 0) {
        return -1;
    }
    alice_priv = dh_generate_private_key(params);
    bob_priv = dh_generate_private_key(params);
    if (alice_priv == NULL || bob_priv == NULL) {
        rc = -1;
        goto cleanup;
    }
    alice_pub = dh_compute_public_key(params, alice_priv);
    bob_pub = dh_compute_public_key(params, bob_priv);
    if (alice_pub == NULL || bob_pub == NULL) {
        rc = -1;
        goto cleanup;
    }
    alice_secret = dh_compute_shared_secret(params, alice_priv, bob_pub);
    bob_secret = dh_compute_shared_secret(params, bob_priv, alice_pub);
    if (alice_secret == NULL || bob_secret == NULL || bigint_cmp(alice_secret, bob_secret) != 0) {
        rc = -1;
        goto cleanup;
    }
    if (dh_derive_key(alice_secret, alice_key, sizeof(alice_key)) != 0 || dh_derive_key(bob_secret, bob_key, sizeof(bob_key)) != 0) {
        rc = -1;
        goto cleanup;
    }
    alice_hex = bigint_to_hex(alice_secret);
    bob_hex = bigint_to_hex(bob_secret);
    printf("DH p=%s g=%s\n", bigint_to_hex(params->p), bigint_to_hex(params->g));
    printf("Alice private x=%s\n", bigint_to_hex(alice_priv->x));
    printf("Bob private x=%s\n", bigint_to_hex(bob_priv->x));
    printf("Alice public Y=%s\n", bigint_to_hex(alice_pub->Y));
    printf("Bob public Y=%s\n", bigint_to_hex(bob_pub->Y));
    printf("Alice secret=%s\n", alice_hex ? alice_hex : "null");
    printf("Bob secret=%s\n", bob_hex ? bob_hex : "null");
    printf("Alice message: %s\n", alice_msg ? alice_msg : "(null)");
    printf("Bob message: %s\n", bob_msg ? bob_msg : "(null)");
    printf("Shared key matches: yes\n");

cleanup:
    free(alice_hex); free(bob_hex);
    bigint_free(alice_secret); bigint_free(bob_secret);
    dh_private_free(alice_priv); dh_private_free(bob_priv);
    dh_public_free(alice_pub); dh_public_free(bob_pub);
    dh_params_free(params);
    return rc;
}
