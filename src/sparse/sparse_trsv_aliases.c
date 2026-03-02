/*
 * sparse_trsv_aliases.c — Triangular solve alias wrappers
 *
 * The primary implementations are:
 *   fb_sparse_{s,d,c,z}_sv  — SpTrSV (triangular solve vector)
 *   fb_sparse_{s,d}_sm      — SpTrSM (triangular solve matrix)
 *
 * Spec names fb_sparse_{s,d,c,z}_trsv and fb_sparse_{s,d}_trsm are aliases
 * mapping to those primary implementations.
 */
#include "fb_sparse.h"
#include <stdint.h>
#include <stdlib.h>


/* ---- SpTRSV aliases ---------------------------------------------------- */

FBR_EXPORT fb_status_t fb_sparse_s_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, float alpha, const float *y, float *x) {
    return fb_sparse_s_sv(mat, op, fill, diag, alpha, y, x);
}

FBR_EXPORT fb_status_t fb_sparse_d_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, double alpha, const double *y, double *x) {
    return fb_sparse_d_sv(mat, op, fill, diag, alpha, y, x);
}

FBR_EXPORT fb_status_t fb_sparse_c_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, float _Complex alpha, const float _Complex *y,
                             float _Complex *x) {
    return fb_sparse_c_sv(mat, op, fill, diag, alpha, y, x);
}

FBR_EXPORT fb_status_t fb_sparse_z_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, double _Complex alpha, const double _Complex *y,
                             double _Complex *x) {
    return fb_sparse_z_sv(mat, op, fill, diag, alpha, y, x);
}

/* ---- SpTRSM aliases ---------------------------------------------------- */

FBR_EXPORT fb_status_t fb_sparse_s_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, float alpha, const float *B, int ldB, float *X,
                             int ldX) {
    return fb_sparse_s_sm(mat, op, fill, diag, n_cols, alpha, B, ldB, X, ldX);
}

FBR_EXPORT fb_status_t fb_sparse_d_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, double alpha, const double *B, int ldB, double *X,
                             int ldX) {
    return fb_sparse_d_sm(mat, op, fill, diag, n_cols, alpha, B, ldB, X, ldX);
}
