/*
 * MUMPS C header layout check.
 *
 * A C caller fills <prefix>mumps_c.h's struct and passes it to the
 * bridge (upstream mumps_c.c), which reads it through upstream's
 * dmumps_c.h / zmumps_c.h at the target width. The two descriptions
 * must agree byte for byte; a solve only notices a disagreement in the
 * fields it happens to use. This test compares sizeof and the offset of
 * fields across the whole struct, for both arithmetics. No MPI, no
 * solver: it only needs the headers.
 *
 * The bridge view comes from mumps_c_layout_probe.c, built with the
 * bridge's compile flags.
 */
#include <stdio.h>

#include "mumps_c_layout_fields.h"
#include TARGET_REAL_HEADER
#include TARGET_COMPLEX_HEADER

MUMPS_C_LAYOUT_DEFINE(consumer_real, TARGET_REAL_STRUC_C)
MUMPS_C_LAYOUT_DEFINE(consumer_complex, TARGET_COMPLEX_STRUC_C)

int mumps_c_layout_bridge_real(size_t *out);
int mumps_c_layout_bridge_complex(size_t *out);

static int compare(const char *which, const size_t *consumer, int nc,
                   const size_t *bridge, int nb)
{
    static const char *const names[] = MUMPS_C_LAYOUT_NAMES;
    int bad = 0;
    if (nc != nb) {
        printf("%s: entry count differs (%d vs %d)\n", which, nc, nb);
        return 1;
    }
    for (int i = 0; i < nc; i++) {
        if (consumer[i] != bridge[i]) {
            printf("%s: %s: consumer header %zu, bridge %zu\n",
                   which, names[i], consumer[i], bridge[i]);
            bad = 1;
        }
    }
    if (!bad)
        printf("%s: %d entries match (sizeof struct = %zu)\n",
               which, nc, consumer[0]);
    return bad;
}

int main(void)
{
    size_t consumer[MUMPS_C_LAYOUT_MAX], bridge[MUMPS_C_LAYOUT_MAX];
    int bad = 0, nc, nb;

    nc = consumer_real(consumer);
    nb = mumps_c_layout_bridge_real(bridge);
    bad |= compare(TARGET_REAL_HEADER, consumer, nc, bridge, nb);

    nc = consumer_complex(consumer);
    nb = mumps_c_layout_bridge_complex(bridge);
    bad |= compare(TARGET_COMPLEX_HEADER, consumer, nc, bridge, nb);

    return bad;
}
