#include "bign.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    CurveParams curve;
    PrivateKey sk;
    PublicKey pk;
    Signature sig;
    const uint8_t message[] = "hello";
    int rc;

    bign_curve_init(&curve);
    rc = bign_generate_keypair(&curve, &sk, &pk);
    if (rc != BIGN_SUCCESS) {
        fprintf(stderr, "keygen failed\n");
        return 1;
    }
    rc = bign_sign(&curve, &sk, message, strlen((const char *)message), &sig);
    if (rc != BIGN_SUCCESS) {
        fprintf(stderr, "sign failed\n");
        return 1;
    }
    rc = bign_verify(&curve, &pk, message, strlen((const char *)message), &sig);
    printf("signature valid = %s\n", rc == BIGN_SUCCESS ? "yes" : "no");
    printf("r=%s s=%s\n", bigint_to_hex(&sig.r), bigint_to_hex(&sig.s));
    if (rc != BIGN_SUCCESS) {
        fprintf(stderr, "signature verification failed\n");
        return 1;
    }
    return 0;
}
