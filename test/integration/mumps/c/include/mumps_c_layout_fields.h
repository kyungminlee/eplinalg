/*
 * Fields of the MUMPS C struct whose offsets the layout check compares
 * between the bridge's view of the struct and the consumer header's.
 *
 * Shared by mumps_c_layout_probe.c (bridge view) and
 * mumps_c_layout_check.c (consumer view) so both sides walk the same
 * list in the same order. The list samples every block of the struct
 * and ends on its last field; together with sizeof it catches a field
 * added, removed or resized anywhere. A field upstream renames or drops
 * is a compile error here, which is the intended signal to revisit it.
 */
#ifndef MUMPS_C_LAYOUT_FIELDS_H
#define MUMPS_C_LAYOUT_FIELDS_H

#include <stddef.h>

#define MUMPS_C_LAYOUT_FIELDS(X) \
    X(sym) X(job) X(icntl) X(keep) X(cntl) X(dkeep) X(keep8) \
    X(n) X(nz) X(nnz) X(irn) X(a) X(a_loc) X(a_elt) X(blkptr) \
    X(perm_in) X(sym_perm) X(uns_perm) X(colsca) X(colsca_from_mumps) \
    X(colsca_loc) X(rowind) X(pivots) X(rhs) X(sol_loc) X(irhs_sparse) \
    X(nrhs) X(schur_mloc) X(mblock) X(ld_rhsintr) X(info) X(infog) \
    X(rinfo) X(rinfog) X(pivnul_list) X(mapping) X(singular_values) \
    X(nb_singular_values) X(size_schur) X(listvar_schur) X(schur) \
    X(wk_user) X(version_number) X(ooc_tmpdir) X(ooc_prefix) \
    X(write_problem) X(lwk_user) X(save_dir) X(save_prefix) \
    X(metis_options) X(instance_number)

/* Define ``static int fn(size_t *out)`` for struct type S. It writes
 * sizeof(S), sizeof of the real and of the working scalar (rinfo[0] and
 * *a), then one offset per field, and returns the number of entries. */
#define MUMPS_C_LAYOUT_OFFSET_(f) out[k++] = offsetof(mumps_c_layout_s_, f);
#define MUMPS_C_LAYOUT_DEFINE(fn, S)                                     \
    static int fn(size_t *out)                                           \
    {                                                                    \
        typedef S mumps_c_layout_s_;                                     \
        int k = 0;                                                       \
        out[k++] = sizeof(mumps_c_layout_s_);                            \
        out[k++] = sizeof(((mumps_c_layout_s_ *)0)->rinfo[0]);           \
        out[k++] = sizeof(*((mumps_c_layout_s_ *)0)->a);                 \
        MUMPS_C_LAYOUT_FIELDS(MUMPS_C_LAYOUT_OFFSET_)                    \
        return k;                                                        \
    }

#define MUMPS_C_LAYOUT_NAME_(f) #f,
#define MUMPS_C_LAYOUT_NAMES \
    { "sizeof(struct)", "sizeof(real)", "sizeof(scalar)", \
      MUMPS_C_LAYOUT_FIELDS(MUMPS_C_LAYOUT_NAME_) }

#define MUMPS_C_LAYOUT_MAX 128

#endif /* MUMPS_C_LAYOUT_FIELDS_H */
