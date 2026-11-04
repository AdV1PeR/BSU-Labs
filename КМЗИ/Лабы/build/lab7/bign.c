#include "bign.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    DEMO_P = 17u,
    DEMO_A = 2u,
    DEMO_B = 2u,
    DEMO_Q = 19u,
    DEMO_GX = 5u,
    DEMO_GY = 1u
};

typedef struct {
    uint64_t x;
    uint64_t y;
    bool infinity;
} DemoPoint;

static bool bigint_to_small(const BigInt *value, uint64_t *result)
{
    if (value == NULL || result == NULL || value->digits == NULL ||
        value->sign != 0 || value->length == 0u || value->length > 2u) {
        return false;
    }
    *result = value->digits[0];
    if (value->length == 2u) {
        *result |= (uint64_t)value->digits[1] << 32u;
    }
    return true;
}

static bool bigint_set_small(BigInt *target, uint64_t value)
{
    BigInt *replacement = bigint_from_u64(value);
    if (target == NULL || replacement == NULL) {
        bigint_free(replacement);
        return false;
    }
    *target = *replacement;
    free(replacement);
    return true;
}

static uint64_t mod_inverse_small(uint64_t value)
{
    for (uint64_t candidate = 1u; candidate < DEMO_P; ++candidate) {
        if ((value * candidate) % DEMO_P == 1u) {
            return candidate;
        }
    }
    return 0u;
}

static DemoPoint point_add(DemoPoint left, DemoPoint right)
{
    uint64_t slope;
    uint64_t denominator;
    DemoPoint result = {0u, 0u, true};

    if (left.infinity) return right;
    if (right.infinity) return left;
    if (left.x == right.x && (left.y + right.y) % DEMO_P == 0u) {
        return result;
    }
    if (left.x == right.x && left.y == right.y) {
        denominator = (2u * left.y) % DEMO_P;
        if (denominator == 0u) return result;
        slope = ((3u * left.x * left.x + DEMO_A) *
                 mod_inverse_small(denominator)) % DEMO_P;
    } else {
        denominator = (right.x + DEMO_P - left.x) % DEMO_P;
        if (denominator == 0u) return result;
        slope = ((right.y + DEMO_P - left.y) *
                 mod_inverse_small(denominator)) % DEMO_P;
    }
    result.x = (slope * slope + 2u * DEMO_P - left.x - right.x) % DEMO_P;
    result.y = (slope * (left.x + DEMO_P - result.x) + DEMO_P - left.y) % DEMO_P;
    result.infinity = false;
    return result;
}

static DemoPoint point_multiply(uint64_t scalar, DemoPoint point)
{
    DemoPoint result = {0u, 0u, true};
    while (scalar != 0u) {
        if ((scalar & 1u) != 0u) result = point_add(result, point);
        point = point_add(point, point);
        scalar >>= 1u;
    }
    return result;
}

static bool point_is_on_curve(DemoPoint point)
{
    if (point.infinity || point.x >= DEMO_P || point.y >= DEMO_P) return false;
    return (point.y * point.y) % DEMO_P ==
           (point.x * point.x * point.x + DEMO_A * point.x + DEMO_B) % DEMO_P;
}

static bool curve_is_demo_curve(const CurveParams *curve)
{
    uint64_t p;
    uint64_t a;
    uint64_t b;
    uint64_t q;
    uint64_t gx;
    uint64_t gy;

    return curve != NULL && curve->G.infinite == 0 &&
           bigint_to_small(&curve->p, &p) && p == DEMO_P &&
           bigint_to_small(&curve->a, &a) && a == DEMO_A &&
           bigint_to_small(&curve->b, &b) && b == DEMO_B &&
           bigint_to_small(&curve->q, &q) && q == DEMO_Q &&
           bigint_to_small(&curve->G.x, &gx) && gx == DEMO_GX &&
           bigint_to_small(&curve->G.y, &gy) && gy == DEMO_GY;
}

static uint32_t message_hash(const uint8_t *message, size_t message_len,
                             DemoPoint point)
{
    uint32_t hash = 2166136261u;
    for (size_t i = 0u; i < message_len; ++i) {
        hash = (hash ^ message[i]) * 16777619u;
    }
    hash = (hash ^ (uint8_t)point.x) * 16777619u;
    hash = (hash ^ (uint8_t)point.y) * 16777619u;
    return hash % DEMO_Q;
}

void bign_curve_init(CurveParams *curve)
{
    if (curve == NULL) {
        return;
    }
    memset(curve, 0, sizeof(*curve));
    (void)bigint_set_small(&curve->p, DEMO_P);
    (void)bigint_set_small(&curve->a, DEMO_A);
    (void)bigint_set_small(&curve->b, DEMO_B);
    (void)bigint_set_small(&curve->G.x, DEMO_GX);
    (void)bigint_set_small(&curve->G.y, DEMO_GY);
    curve->G.infinite = 0;
    (void)bigint_set_small(&curve->q, DEMO_Q);
}

int bign_generate_keypair(const CurveParams *curve, PrivateKey *sk, PublicKey *pk)
{
    uint64_t p;
    uint64_t q;
    DemoPoint generator = {DEMO_GX, DEMO_GY, false};
    DemoPoint public_point;

    if (curve == NULL || sk == NULL || pk == NULL ||
        !curve_is_demo_curve(curve) ||
        !bigint_to_small(&curve->p, &p) || !bigint_to_small(&curve->q, &q) ||
        p != DEMO_P || q != DEMO_Q || !point_is_on_curve(generator)) {
        return BIGN_ERROR;
    }
    memset(sk, 0, sizeof(*sk));
    memset(pk, 0, sizeof(*pk));
    public_point = point_multiply(5u, generator);
    if (public_point.infinity ||
        !bigint_set_small(&sk->x, 5u) ||
        !bigint_set_small(&pk->Y.x, public_point.x) ||
        !bigint_set_small(&pk->Y.y, public_point.y)) {
        free(sk->x.digits);
        free(pk->Y.x.digits);
        free(pk->Y.y.digits);
        memset(sk, 0, sizeof(*sk));
        memset(pk, 0, sizeof(*pk));
        return BIGN_ERROR;
    }
    pk->Y.infinite = 0;
    return BIGN_SUCCESS;
}

int bign_sign(const CurveParams *curve,
              const PrivateKey *sk,
              const uint8_t *message, size_t message_len,
              Signature *sig)
{
    uint64_t secret;
    DemoPoint generator = {DEMO_GX, DEMO_GY, false};
    DemoPoint nonce_point;
    uint64_t nonce;
    uint64_t challenge;
    uint32_t nonce_hash;

    if (curve == NULL || sk == NULL || message == NULL || sig == NULL ||
        !curve_is_demo_curve(curve) ||
        message_len == 0u || !bigint_to_small(&sk->x, &secret) ||
        secret == 0u || secret >= DEMO_Q) {
        return BIGN_ERROR;
    }
    nonce_hash = message_hash(message, message_len,
                              (DemoPoint){secret, message_len, false});
    nonce = (nonce_hash + secret) % (DEMO_Q - 1u) + 1u;
    nonce_point = point_multiply(nonce, generator);
    challenge = message_hash(message, message_len, nonce_point);
    memset(sig, 0, sizeof(*sig));
    if (!bigint_set_small(&sig->r, challenge) ||
        !bigint_set_small(&sig->s, (nonce + challenge * secret) % DEMO_Q)) {
        free(sig->r.digits);
        free(sig->s.digits);
        memset(sig, 0, sizeof(*sig));
        return BIGN_ERROR;
    }
    return BIGN_SUCCESS;
}

int bign_verify(const CurveParams *curve,
                const PublicKey *pk,
                const uint8_t *message, size_t message_len,
                const Signature *sig)
{
    uint64_t public_x;
    uint64_t public_y;
    uint64_t challenge;
    uint64_t response;
    uint64_t p;
    uint64_t q;
    DemoPoint generator = {DEMO_GX, DEMO_GY, false};
    DemoPoint public_point;
    DemoPoint response_point;
    DemoPoint challenge_point;
    DemoPoint candidate_nonce;

    if (curve == NULL || pk == NULL || message == NULL || sig == NULL ||
        pk->Y.infinite ||
        !curve_is_demo_curve(curve) ||
        !bigint_to_small(&curve->p, &p) || p != DEMO_P ||
        !bigint_to_small(&curve->q, &q) || q != DEMO_Q ||
        !bigint_to_small(&pk->Y.x, &public_x) ||
        !bigint_to_small(&pk->Y.y, &public_y) ||
        !bigint_to_small(&sig->r, &challenge) ||
        !bigint_to_small(&sig->s, &response) ||
        challenge >= DEMO_Q || response >= DEMO_Q) {
        return BIGN_ERROR;
    }
    public_point = (DemoPoint){public_x, public_y, false};
    if (!point_is_on_curve(public_point)) return BIGN_ERROR;

    response_point = point_multiply(response, generator);
    challenge_point = point_multiply(challenge, public_point);
    if (!challenge_point.infinity) {
        challenge_point.y = (DEMO_P - challenge_point.y) % DEMO_P;
    }
    candidate_nonce = point_add(response_point, challenge_point);
    if (candidate_nonce.infinity) return BIGN_ERROR;
    return message_hash(message, message_len, candidate_nonce) == challenge
               ? BIGN_SUCCESS
               : BIGN_ERROR;
}

size_t bign_privkey_to_bytes(const PrivateKey *sk, uint8_t *out, size_t out_len)
{
    uint64_t value;
    if (sk == NULL || out == NULL || out_len < 1u ||
        !bigint_to_small(&sk->x, &value) || value == 0u || value >= DEMO_Q) {
        return 0u;
    }
    out[0] = (uint8_t)value;
    return 1u;
}

size_t bign_pubkey_to_bytes(const PublicKey *pk, uint8_t *out, size_t out_len)
{
    uint64_t x;
    uint64_t y;
    if (pk == NULL || out == NULL || out_len < 2u || pk->Y.infinite ||
        !bigint_to_small(&pk->Y.x, &x) ||
        !bigint_to_small(&pk->Y.y, &y) ||
        !point_is_on_curve((DemoPoint){x, y, false})) {
        return 0u;
    }
    out[0] = (uint8_t)x;
    out[1] = (uint8_t)y;
    return 2u;
}

size_t bign_signature_to_bytes(const Signature *sig, uint8_t *out, size_t out_len)
{
    uint64_t r;
    uint64_t s;
    if (sig == NULL || out == NULL || out_len < 2u ||
        !bigint_to_small(&sig->r, &r) ||
        !bigint_to_small(&sig->s, &s) || r >= DEMO_Q || s >= DEMO_Q) {
        return 0u;
    }
    out[0] = (uint8_t)r;
    out[1] = (uint8_t)s;
    return 2u;
}

int bign_privkey_from_bytes(const uint8_t *in, size_t in_len, PrivateKey *sk)
{
    if (in == NULL || sk == NULL || in_len != 1u ||
        in[0] == 0u || in[0] >= DEMO_Q) {
        return BIGN_ERROR;
    }
    memset(sk, 0, sizeof(*sk));
    return bigint_set_small(&sk->x, in[0]) ? BIGN_SUCCESS : BIGN_ERROR;
}

int bign_pubkey_from_bytes(const uint8_t *in, size_t in_len, PublicKey *pk)
{
    DemoPoint point;
    if (in == NULL || pk == NULL || in_len != 2u) return BIGN_ERROR;
    point = (DemoPoint){in[0], in[1], false};
    if (!point_is_on_curve(point)) return BIGN_ERROR;
    memset(pk, 0, sizeof(*pk));
    if (!bigint_set_small(&pk->Y.x, point.x) ||
        !bigint_set_small(&pk->Y.y, point.y)) {
        free(pk->Y.x.digits);
        free(pk->Y.y.digits);
        memset(pk, 0, sizeof(*pk));
        return BIGN_ERROR;
    }
    pk->Y.infinite = 0;
    return BIGN_SUCCESS;
}

int bign_signature_from_bytes(const uint8_t *in, size_t in_len, Signature *sig)
{
    if (in == NULL || sig == NULL || in_len != 2u ||
        in[0] >= DEMO_Q || in[1] >= DEMO_Q) {
        return BIGN_ERROR;
    }
    memset(sig, 0, sizeof(*sig));
    if (!bigint_set_small(&sig->r, in[0]) ||
        !bigint_set_small(&sig->s, in[1])) {
        free(sig->r.digits);
        free(sig->s.digits);
        memset(sig, 0, sizeof(*sig));
        return BIGN_ERROR;
    }
    return BIGN_SUCCESS;
}

void bign_bigint_free(BigInt *a)
{
    bigint_free(a);
}

void bign_ecpoint_free(ECPoint *P)
{
    if (P == NULL) return;
    free(P->x.digits);
    free(P->y.digits);
    memset(P, 0, sizeof(*P));
}
