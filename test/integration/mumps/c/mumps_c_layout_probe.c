/*
 * Bridge-side half of the MUMPS C header layout check.
 *
 * Compiled twice (real, complex) with exactly the flags the mumps_c.c
 * bridge objects get: upstream dmumps_c.h / zmumps_c.h, the struct
 * renamed with -D, and mumps_c_types_extended.h force-included. It
 * reports the layout the bridge therefore uses, for
 * mumps_c_layout_check.c to compare against the consumer headers.
 */
#include "mumps_c_layout_fields.h"

#if defined(MUMPS_C_LAYOUT_REAL)
#  include "dmumps_c.h"
#  define PROBE_STRUC DMUMPS_STRUC_C
#  define PROBE_NAME  mumps_c_layout_bridge_real
#elif defined(MUMPS_C_LAYOUT_COMPLEX)
#  include "zmumps_c.h"
#  define PROBE_STRUC ZMUMPS_STRUC_C
#  define PROBE_NAME  mumps_c_layout_bridge_complex
#else
#  error "define MUMPS_C_LAYOUT_REAL or MUMPS_C_LAYOUT_COMPLEX"
#endif

MUMPS_C_LAYOUT_DEFINE(fill, PROBE_STRUC)

int PROBE_NAME(size_t *out)
{
    return fill(out);
}
