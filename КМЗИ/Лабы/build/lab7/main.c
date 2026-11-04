#include "bign.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    CurveParams curve = {0};
    PrivateKey sk = {0};
    PublicKey pk = {0};
    Signature sig = {0};
    PublicKey decoded_pk = {0};
    Signature decoded_sig = {0};
    const uint8_t message[] = "hello";
    const uint8_t altered_message[] = "hellO";
    uint8_t public_bytes[2];
    uint8_t signature_bytes[2];
    char *r_hex = NULL;
    char *s_hex = NULL;
    int rc = 1;

    bign_curve_init(&curve);
    if (curve.p.digits == NULL || curve.q.digits == NULL ||
        curve.G.x.digits == NULL || curve.G.y.digits == NULL) {
        fprintf(stderr, "curve initialization failed\n");
        goto cleanup;
    }
    rc = bign_generate_keypair(&curve, &sk, &pk);
    if (rc != BIGN_SUCCESS) {
        fprintf(stderr, "keygen failed\n");
        goto cleanup;
    }
    rc = bign_sign(&curve, &sk, message, strlen((const char *)message), &sig);
    if (rc != BIGN_SUCCESS) {
        fprintf(stderr, "sign failed\n");
        goto cleanup;
    }
    if (bign_pubkey_to_bytes(&pk, public_bytes, sizeof(public_bytes)) !=
            sizeof(public_bytes) ||
        bign_signature_to_bytes(&sig, signature_bytes,
                                sizeof(signature_bytes)) != sizeof(signature_bytes) ||
        bign_pubkey_from_bytes(public_bytes, sizeof(public_bytes),
                               &decoded_pk) != BIGN_SUCCESS ||
        bign_signature_from_bytes(signature_bytes, sizeof(signature_bytes),
                                  &decoded_sig) != BIGN_SUCCESS) {
        fprintf(stderr, "key or signature serialization failed\n");
        goto cleanup;
    }
    rc = bign_verify(&curve, &decoded_pk, message,
                     strlen((const char *)message), &decoded_sig);
    if (rc != BIGN_SUCCESS) {
        fprintf(stderr, "signature verification failed\n");
        goto cleanup;
    }
    if (bign_verify(&curve, &decoded_pk, altered_message,
                    strlen((const char *)altered_message),
                    &decoded_sig) == BIGN_SUCCESS) {
        fprintf(stderr, "tampered message was accepted\n");
        goto cleanup;
    }
    r_hex = bigint_to_hex(&sig.r);
    s_hex = bigint_to_hex(&sig.s);
    if (r_hex == NULL || s_hex == NULL) {
        fprintf(stderr, "signature formatting failed\n");
        goto cleanup;
    }
    puts("signature valid = yes");
    puts("serialized signature round-trip = yes");
    puts("tampered message rejected = yes");
    printf("r=%s s=%s\n", r_hex, s_hex);
    rc = 0;

cleanup:
    free(r_hex);
    free(s_hex);
    free(curve.p.digits);
    free(curve.a.digits);
    free(curve.b.digits);
    free(curve.G.x.digits);
    free(curve.G.y.digits);
    free(curve.q.digits);
    free(sk.x.digits);
    free(pk.Y.x.digits);
    free(pk.Y.y.digits);
    free(decoded_pk.Y.x.digits);
    free(decoded_pk.Y.y.digits);
    free(sig.r.digits);
    free(sig.s.digits);
    free(decoded_sig.r.digits);
    free(decoded_sig.s.digits);
    return rc;
}
