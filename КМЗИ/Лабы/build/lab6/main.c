#include "dh.h"

#include <stdio.h>
#include <stdlib.h>

static int print_bigint(const char *label, const BigInt *value)
{
    char *hex = bigint_to_hex(value);
    if (hex == NULL) {
        fprintf(stderr, "Could not format %s\n", label);
        return -1;
    }
    printf("%s%s\n", label, hex);
    free(hex);
    return 0;
}

int main(void)
{
    DH_Params *params = NULL;
    DH_PrivateKey *alice = NULL;
    DH_PrivateKey *bob = NULL;
    DH_PublicKey *alice_pub = NULL;
    DH_PublicKey *bob_pub = NULL;
    BigInt *alice_secret = NULL;
    BigInt *bob_secret = NULL;
    int rc = 0;

    if (dh_generate_prime(&params, 5u, true) != 0) {
        fprintf(stderr, "dh_generate_prime failed\n");
        return 1;
    }
    alice = dh_generate_private_key(params);
    bob = dh_generate_private_key(params);
    if (alice == NULL || bob == NULL) {
        fprintf(stderr, "private generation failed\n");
        rc = 1;
        goto cleanup;
    }
    bigint_free(bob->x);
    bob->x = bigint_from_u64(7u);
    if (bob->x == NULL) {
        fprintf(stderr, "private key setup failed\n");
        rc = 1;
        goto cleanup;
    }
    alice_pub = dh_compute_public_key(params, alice);
    bob_pub = dh_compute_public_key(params, bob);
    if (alice_pub == NULL || bob_pub == NULL) {
        fprintf(stderr, "public generation failed\n");
        rc = 1;
        goto cleanup;
    }
    alice_secret = dh_compute_shared_secret(params, alice, bob_pub);
    bob_secret = dh_compute_shared_secret(params, bob, alice_pub);
    if (alice_secret == NULL || bob_secret == NULL) {
        fprintf(stderr, "shared secret failed\n");
        rc = 1;
        goto cleanup;
    }
    if (bigint_cmp(alice_secret, bob_secret) != 0) {
        fprintf(stderr, "shared-secret mismatch\n");
        rc = 1;
        goto cleanup;
    }
    if (print_bigint("Alice secret: ", alice_secret) != 0 ||
        print_bigint("Bob secret: ", bob_secret) != 0) {
        rc = 1;
        goto cleanup;
    }
    puts("match=yes");

cleanup:
    bigint_free(alice_secret);
    bigint_free(bob_secret);
    dh_private_free(alice);
    dh_private_free(bob);
    dh_public_free(alice_pub);
    dh_public_free(bob_pub);
    dh_params_free(params);
    return rc;
}
