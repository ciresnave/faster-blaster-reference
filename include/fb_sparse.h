/**
 * fb_sparse.h — Sparse BLAS (Inspector-Executor Interface)
 *
 * Modern format-agnostic API modelled on oneMKL Sparse BLAS.
 * The reference implementation uses CSR format internally.
 * Supported formats: CSR, CSC, COO, DIA, BSR, ELLPACK.
 */
#ifndef FB_SPARSE_H
#define FB_SPARSE_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * Format and operation enumerations
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_SPARSE_CSR,
    FB_SPARSE_CSC,
    FB_SPARSE_COO,
    FB_SPARSE_DIA,
    FB_SPARSE_BSR,
    FB_SPARSE_ELLPACK
} fb_sparse_format_t;

typedef enum { FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_TRANSPOSE, FB_SPARSE_CONJUGATE_TRANSPOSE } fb_sparse_operation_t;

typedef enum {
    FB_SPARSE_FILL_FULL, /**< Operations on full (non-triangular) matrix */
    FB_SPARSE_FILL_LOWER,
    FB_SPARSE_FILL_UPPER
} fb_sparse_fill_mode_t;

typedef enum { FB_SPARSE_DIAG_NON_UNIT, FB_SPARSE_DIAG_UNIT } fb_sparse_diag_type_t;

/** Opaque sparse matrix handle */
typedef struct fb_sparse_mat fb_sparse_mat_t;

/* -------------------------------------------------------------------------
 * INSPECTOR PHASE — Matrix Creation (12 ops per data type + generic = ~52 ops)
 * ------------------------------------------------------------------------- */

/* Create from CSR arrays */
FBR_EXPORT fb_status_t fb_sparse_s_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   float *values);
FBR_EXPORT fb_status_t fb_sparse_d_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   double *values);
FBR_EXPORT fb_status_t fb_sparse_c_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   float _Complex *values);
FBR_EXPORT fb_status_t fb_sparse_z_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   double _Complex *values);

/* Create from COO (triplet) arrays */
FBR_EXPORT fb_status_t fb_sparse_s_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   float *values);
FBR_EXPORT fb_status_t fb_sparse_d_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   double *values);
FBR_EXPORT fb_status_t fb_sparse_c_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   float _Complex *values);
FBR_EXPORT fb_status_t fb_sparse_z_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   double _Complex *values);

/* Create from BSR (block-CSR) arrays */
FBR_EXPORT fb_status_t fb_sparse_s_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, float *values);
FBR_EXPORT fb_status_t fb_sparse_d_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, double *values);
FBR_EXPORT fb_status_t fb_sparse_c_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, float _Complex *values);
FBR_EXPORT fb_status_t fb_sparse_z_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, double _Complex *values);

/* Set analysis hints (for backend optimizations) */
FBR_EXPORT fb_status_t fb_sparse_set_mv_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int expected_calls);
FBR_EXPORT fb_status_t fb_sparse_set_mm_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, int expected_calls);
FBR_EXPORT fb_status_t fb_sparse_set_sv_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                                  fb_sparse_diag_type_t diag, int expected_calls);

/* Optimize (analysis + reordering; no-op in reference, validates structure) */
FBR_EXPORT fb_status_t fb_sparse_optimize(fb_sparse_mat_t *mat);

/* Export back to user format */
FBR_EXPORT fb_status_t fb_sparse_export_csr_s(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                                   float **values);
FBR_EXPORT fb_status_t fb_sparse_export_csr_d(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                                   double **values);
/* Generic export (any dtype; values pointer is void*) */
FBR_EXPORT fb_status_t fb_sparse_export(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                             void **values);

/* Matrix property queries */
FBR_EXPORT fb_status_t fb_sparse_get_size(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz);
FBR_EXPORT fb_status_t fb_sparse_get_format(fb_sparse_mat_t *mat, int *format_out);

/* Destroy handle */
FBR_EXPORT void fb_sparse_destroy(fb_sparse_mat_t *mat);

/* -------------------------------------------------------------------------
 * EXECUTOR PHASE — Sparse Matrix-Vector (SpMV) (~16 ops per precision = ~32)
 * y := alpha * op(A) * x + beta * y
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_s_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, float alpha, const float *x, float beta,
                           float *y);
FBR_EXPORT fb_status_t fb_sparse_d_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, double alpha, const double *x, double beta,
                           double *y);
FBR_EXPORT fb_status_t fb_sparse_c_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, float _Complex alpha,
                           const float _Complex *x, float _Complex beta, float _Complex *y);
FBR_EXPORT fb_status_t fb_sparse_z_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, double _Complex alpha,
                           const double _Complex *x, double _Complex beta, double _Complex *y);

/* SpMM: C := alpha * op(A) * B + beta * C (dense B, C) */
FBR_EXPORT fb_status_t fb_sparse_s_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, float alpha, const float *B,
                           int ldB, float beta, float *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_d_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, double alpha, const double *B,
                           int ldB, double beta, double *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_c_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, float _Complex alpha,
                           const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, double _Complex alpha,
                           const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC);

/* SpSV: sparse triangular solve op(A)*x = alpha*y, output in x */
FBR_EXPORT fb_status_t fb_sparse_s_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, float alpha, const float *y, float *x);
FBR_EXPORT fb_status_t fb_sparse_d_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, double alpha, const double *y, double *x);
FBR_EXPORT fb_status_t fb_sparse_c_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, float _Complex alpha, const float _Complex *y,
                           float _Complex *x);
FBR_EXPORT fb_status_t fb_sparse_z_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, double _Complex alpha, const double _Complex *y,
                           double _Complex *x);

/* SpSM: sparse triangular matrix-matrix solve */
FBR_EXPORT fb_status_t fb_sparse_s_sm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, float alpha, const float *B, int ldB, float *X,
                           int ldX);
FBR_EXPORT fb_status_t fb_sparse_d_sm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, double alpha, const double *B, int ldB, double *X,
                           int ldX);

/* -------------------------------------------------------------------------
 * UTILITY — Format conversion
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_coo_to_csr(int rows, int nnz, const int *row_ind, const int *col_ind, int *row_ptr_out);
FBR_EXPORT fb_status_t fb_sparse_csr_to_coo(int rows, const int *row_ptr, int nnz, int *row_ind_out);

/* -------------------------------------------------------------------------
 * ITERATIVE SOLVERS — Built on SpMV
 * (~30 ops: cg, bicgstab, gmres, pcg + precond variants × s/d = ~32 total,
 *  but most preconditioners are in fb_sparse_precond.h / Section Tier 2)
 * ------------------------------------------------------------------------- */
typedef int (*fb_sparse_mv_func)(void *context, const void *x, void *y); /* y := A*x, user-provided */

FBR_EXPORT fb_status_t fb_sparse_cg_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol, int *iters_out,
                           float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_cg_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                           int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_cg_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b, int max_iter,
                           float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_cg_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b, int max_iter,
                           double tol, int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicgstab_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                                 int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicgstab_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                                 int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicgstab_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b, int max_iter,
                                 float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicgstab_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b, int max_iter,
                                 double tol, int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_gmres_s(fb_sparse_mat_t *A, int n, int restart, float *x, const float *b, int max_iter, float tol,
                              int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_gmres_d(fb_sparse_mat_t *A, int n, int restart, double *x, const double *b, int max_iter,
                              double tol, int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_gmres_c(fb_sparse_mat_t *A, int n, int restart, float _Complex *x, const float _Complex *b,
                              int max_iter, float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_gmres_z(fb_sparse_mat_t *A, int n, int restart, double _Complex *x, const double _Complex *b,
                              int max_iter, double tol, int *iters_out, double *resid_out);

/* Additional iterative solvers */
FBR_EXPORT fb_status_t fb_sparse_bicg_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                             int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicg_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                             int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicg_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b, int max_iter,
                             float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicg_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b, int max_iter,
                             double tol, int *iters_out, double *resid_out);

FBR_EXPORT fb_status_t fb_sparse_minres_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                               int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_minres_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                               int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_minres_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b, int max_iter,
                               float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_minres_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b, int max_iter,
                               double tol, int *iters_out, double *resid_out);

FBR_EXPORT fb_status_t fb_sparse_qmr_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                            int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_qmr_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                            int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_qmr_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b, int max_iter,
                            float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_qmr_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b, int max_iter,
                            double tol, int *iters_out, double *resid_out);

FBR_EXPORT fb_status_t fb_sparse_tfqmr_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                              int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_tfqmr_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                              int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_tfqmr_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b, int max_iter,
                              float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_tfqmr_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b, int max_iter,
                              double tol, int *iters_out, double *resid_out);

/* Flexible GMRES (allows variable preconditioner) */
FBR_EXPORT fb_status_t fb_sparse_fgmres_s(fb_sparse_mat_t *A, int n, int restart, float *x, const float *b, int max_iter,
                               float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_fgmres_d(fb_sparse_mat_t *A, int n, int restart, double *x, const double *b, int max_iter,
                               double tol, int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_fgmres_c(fb_sparse_mat_t *A, int n, int restart, float _Complex *x, const float _Complex *b,
                               int max_iter, float tol, int *iters_out, float *resid_out);
FBR_EXPORT fb_status_t fb_sparse_fgmres_z(fb_sparse_mat_t *A, int n, int restart, double _Complex *x, const double _Complex *b,
                               int max_iter, double tol, int *iters_out, double *resid_out);

/* -------------------------------------------------------------------------
 * HERMITIAN SPARSE OPERATIONS (complex only)
 * SpHMV: y := alpha * A_hermitian * x + beta * y
 * SpHMM: C := alpha * A_hermitian * B + beta * C
 *        Both operations require a square matrix; SpHMM also requires ldB and
 *        ldC at least rows(A).
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_c_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float _Complex alpha,
                              const float _Complex *x, float _Complex beta, float _Complex *y);
FBR_EXPORT fb_status_t fb_sparse_z_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double _Complex alpha,
                              const double _Complex *x, double _Complex beta, double _Complex *y);

FBR_EXPORT fb_status_t fb_sparse_c_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float _Complex alpha,
                              const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double _Complex alpha,
                              const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC);

/* Dense output C := alpha * op(A) * op(A)^H + beta * C, where op(A) is A or A^H.
 * ldC must be at least rows(A) for NON_TRANSPOSE and at least cols(A) for
 * CONJUGATE_TRANSPOSE. */
FBR_EXPORT fb_status_t fb_sparse_c_herk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op,
                                        float alpha, float beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_herk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op,
                                        double alpha, double beta, double _Complex *C, int ldC);

/* Dense output C := alpha * A * B^H + conj(alpha) * B * A^H + beta * C.
 * A and B must have identical shapes, and ldC must be at least rows(A). */
FBR_EXPORT fb_status_t fb_sparse_c_her2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                                         float _Complex alpha, float beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_her2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                                         double _Complex alpha, double beta, double _Complex *C, int ldC);

/* -------------------------------------------------------------------------
 * SPARSE MATRIX ADDITION: C = alpha*A + beta*B
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_add_s(fb_sparse_mat_t **C_out, float alpha, fb_sparse_mat_t *A, float beta, fb_sparse_mat_t *B);
FBR_EXPORT fb_status_t fb_sparse_add_d(fb_sparse_mat_t **C_out, double alpha, fb_sparse_mat_t *A, double beta, fb_sparse_mat_t *B);
FBR_EXPORT fb_status_t fb_sparse_add_c(fb_sparse_mat_t **C_out, float _Complex alpha, fb_sparse_mat_t *A, float _Complex beta, fb_sparse_mat_t *B);
FBR_EXPORT fb_status_t fb_sparse_add_z(fb_sparse_mat_t **C_out, double _Complex alpha, fb_sparse_mat_t *A, double _Complex beta, fb_sparse_mat_t *B);

/* -------------------------------------------------------------------------
 * TRIANGULAR SOLVE aliases (spec names: fb_sparse_trsv / fb_sparse_trsm)
 * The precision-specific names fb_sparse_{s,d,c,z}_sv / _sm are the primary
 * implementations; these aliases forward to them.
 * ------------------------------------------------------------------------- */
/* Dense output x := op(mat)^{-1} * (alpha * y). The sparse triangular matrix must
 * be square. */
FBR_EXPORT fb_status_t fb_sparse_s_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, float alpha, const float *y, float *x);
FBR_EXPORT fb_status_t fb_sparse_d_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, double alpha, const double *y, double *x);
FBR_EXPORT fb_status_t fb_sparse_c_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, float _Complex alpha, const float _Complex *y,
                             float _Complex *x);
FBR_EXPORT fb_status_t fb_sparse_z_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, double _Complex alpha, const double _Complex *y,
                             double _Complex *x);

/* Dense output X := op(mat)^{-1} * (alpha * B). The sparse triangular matrix must
 * be square, and ldB/ldX must each be at least mat->rows. */
FBR_EXPORT fb_status_t fb_sparse_s_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, float alpha, const float *B, int ldB, float *X,
                             int ldX);
FBR_EXPORT fb_status_t fb_sparse_d_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, double alpha, const double *B, int ldB, double *X,
                             int ldX);
FBR_EXPORT fb_status_t fb_sparse_c_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, float _Complex alpha, const float _Complex *B,
                             int ldB, float _Complex *X, int ldX);
FBR_EXPORT fb_status_t fb_sparse_z_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, double _Complex alpha, const double _Complex *B,
                             int ldB, double _Complex *X, int ldX);

/* -------------------------------------------------------------------------
 * PRECONDITIONER APPLY: y := P^{-1} * x
 * Real variants use a diagonal (Jacobi) preconditioner built from the matrix
 * diagonal, treating zero diagonals as 1. Complex variants use an identity
 * preconditioner in this reference implementation.
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_precond_apply_s(fb_sparse_mat_t *mat, const float *x, float *y);
FBR_EXPORT fb_status_t fb_sparse_precond_apply_d(fb_sparse_mat_t *mat, const double *x, double *y);
FBR_EXPORT fb_status_t fb_sparse_precond_apply_c(fb_sparse_mat_t *mat, const float _Complex *x, float _Complex *y);
FBR_EXPORT fb_status_t fb_sparse_precond_apply_z(fb_sparse_mat_t *mat, const double _Complex *x, double _Complex *y);

/* -------------------------------------------------------------------------
 * 2:4 STRUCTURED SPARSITY PRUNING
 * Prunes matrix to have at most 2 non-zeros per each group of 4 elements
 * (keeps the 2 largest |values| per group of 4 consecutive in a row).
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_prune_to_2_4_s(fb_sparse_mat_t **out, fb_sparse_mat_t *in);
FBR_EXPORT fb_status_t fb_sparse_prune_to_2_4_d(fb_sparse_mat_t **out, fb_sparse_mat_t *in);

/* -------------------------------------------------------------------------
 * MATRIX METADATA SETTERS  (hints/attributes; no-op in reference impl)
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_SPARSE_MATRIX_GENERAL,
    FB_SPARSE_MATRIX_SYMMETRIC,
    FB_SPARSE_MATRIX_HERMITIAN,
    FB_SPARSE_MATRIX_TRIANGULAR
} fb_sparse_matrix_type_t;

FBR_EXPORT fb_status_t fb_sparse_set_diag_type(fb_sparse_mat_t *mat, fb_sparse_diag_type_t diag_type);
FBR_EXPORT fb_status_t fb_sparse_set_fill_mode(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill_mode);
FBR_EXPORT fb_status_t fb_sparse_set_matrix_type(fb_sparse_mat_t *mat, fb_sparse_matrix_type_t matrix_type);

/* -------------------------------------------------------------------------
 * MATRIX COPY AND FORMAT CONVERSION
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_copy(fb_sparse_mat_t **dst, fb_sparse_mat_t *src);
/* Convert (creates a new matrix in the requested format; reference always uses CSR internally) */
FBR_EXPORT fb_status_t fb_sparse_convert_csr(fb_sparse_mat_t **dst, fb_sparse_mat_t *src);
FBR_EXPORT fb_status_t fb_sparse_convert_coo(fb_sparse_mat_t **dst, fb_sparse_mat_t *src);
FBR_EXPORT fb_status_t fb_sparse_convert_bsr(fb_sparse_mat_t **dst, fb_sparse_mat_t *src, int block_size);
/* CSC format creator */
FBR_EXPORT fb_status_t fb_sparse_s_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   float *values);
FBR_EXPORT fb_status_t fb_sparse_d_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   double *values);
FBR_EXPORT fb_status_t fb_sparse_c_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   float _Complex *values);
FBR_EXPORT fb_status_t fb_sparse_z_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   double _Complex *values);

/* -------------------------------------------------------------------------
 * GENERIC PRECISION DISPATCH WRAPPERS (spec names without precision prefix)
 * Dispatches to precison-specific {s,d,c,z} variant based on matrix dtype.
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_spmv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, const void *alpha, const void *x,
                           const void *beta, void *y);
FBR_EXPORT fb_status_t fb_sparse_spmm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, const void *alpha, const void *B,
                           int ldB, const void *beta, void *C, int ldC);

/* -------------------------------------------------------------------------
 * APPENDIX GENERIC ALIASES (precision-dispatch wrappers)
 * dtype values for create_*: 0=float, 1=double, 2=complex float, 3=complex double
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_create_csr(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *row_ptr,
                                 int *col_ind, void *values);
FBR_EXPORT fb_status_t fb_sparse_create_coo(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *row_ind,
                                 int *col_ind, void *values);
FBR_EXPORT fb_status_t fb_sparse_create_csc(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *col_ptr,
                                 int *row_ind, void *values);
FBR_EXPORT fb_status_t fb_sparse_create_bsr(fb_sparse_mat_t **mat, int dtype, int block_rows, int block_cols, int nnzb,
                                 int block_size, int *row_ptr, int *col_ind, void *values);

FBR_EXPORT fb_status_t fb_sparse_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, const void *alpha, const void *x,
                         const void *beta, void *y);
FBR_EXPORT fb_status_t fb_sparse_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, const void *alpha, const void *B,
                         int ldB, const void *beta, void *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, const void *alpha, const void *y, void *x);
FBR_EXPORT fb_status_t fb_sparse_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, const void *alpha, const void *B, int ldB, void *X,
                           int ldX);

FBR_EXPORT fb_status_t fb_sparse_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, const void *alpha, const void *x,
                           const void *beta, void *y);
FBR_EXPORT fb_status_t fb_sparse_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, const void *alpha,
                           const void *B, int ldB, const void *beta, void *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, const void *alpha,
                           const void *beta, void *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, const void *alpha,
                            const void *beta, void *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, const void *alpha, const void *x,
                            const void *beta, void *y);
FBR_EXPORT fb_status_t fb_sparse_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, const void *alpha,
                            const void *B, int ldB, const void *beta, void *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_herk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op,
                                      const void *alpha, const void *beta, void *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_her2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                                       const void *alpha, const void *beta, void *C, int ldC);

FBR_EXPORT fb_status_t fb_sparse_add(fb_sparse_mat_t **C_out, const void *alpha, fb_sparse_mat_t *A, const void *beta,
                          fb_sparse_mat_t *B);
FBR_EXPORT fb_status_t fb_sparse_prune_to_2_4(fb_sparse_mat_t **out, fb_sparse_mat_t *in);

FBR_EXPORT fb_status_t fb_sparse_cg(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                         int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicg(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                           int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_bicgstab(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                               int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_gmres(fb_sparse_mat_t *A, int n, int restart, void *x, const void *b, int max_iter, double tol,
                            int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_fgmres(fb_sparse_mat_t *A, int n, int restart, void *x, const void *b, int max_iter,
                             double tol, int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_minres(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                             int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_qmr(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                          int *iters_out, double *resid_out);
FBR_EXPORT fb_status_t fb_sparse_tfqmr(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                            int *iters_out, double *resid_out);

FBR_EXPORT fb_status_t fb_sparse_precond_apply(fb_sparse_mat_t *mat, const void *x, void *y);
FBR_EXPORT fb_status_t fb_sparse_precond_gs(fb_sparse_mat_t *mat, const void *x, void *y);
FBR_EXPORT fb_status_t fb_sparse_precond_trsv_lower(fb_sparse_mat_t *mat, const void *y, void *x);
FBR_EXPORT fb_status_t fb_sparse_precond_jacobi_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A);
FBR_EXPORT fb_status_t fb_sparse_precond_ilu0_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A);
FBR_EXPORT fb_status_t fb_sparse_precond_ilup_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A, int level);
FBR_EXPORT fb_status_t fb_sparse_precond_ic0_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A);

/* -------------------------------------------------------------------------
 * SYMMETRIC SPARSE OPERATIONS
 * Symmetric SpMV/SpMM: treats stored lower/upper triangle as full symmetric.
 * SpMV requires a square matrix. SpMM requires a square matrix and ldB/ldC at
 * least rows(mat).
 * Symmetric rank-k update: C := alpha*A*A^T + beta*C  (SpSYRK reference)
 * ------------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_sparse_s_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float alpha, const float *x, float beta,
                             float *y);
FBR_EXPORT fb_status_t fb_sparse_d_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double alpha, const double *x,
                             double beta, double *y);
FBR_EXPORT fb_status_t fb_sparse_c_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float _Complex alpha,
                             const float _Complex *x, float _Complex beta, float _Complex *y);
FBR_EXPORT fb_status_t fb_sparse_z_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double _Complex alpha,
                             const double _Complex *x, double _Complex beta, double _Complex *y);

FBR_EXPORT fb_status_t fb_sparse_s_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float alpha, const float *B,
                             int ldB, float beta, float *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_d_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double alpha,
                             const double *B, int ldB, double beta, double *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_c_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float _Complex alpha,
                              const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double _Complex alpha,
                              const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC);

/* Dense output C := alpha * op(A) * op(A)^T + beta * C.
 * NON_TRANSPOSE produces rows(A) × rows(A); TRANSPOSE produces cols(A) × cols(A).
 * Real precisions treat CONJUGATE_TRANSPOSE as TRANSPOSE. Complex SYRK supports
 * only NON_TRANSPOSE and TRANSPOSE because conjugation changes the operation.
 * ldC must be at least the output dimension selected by op(A). */
FBR_EXPORT fb_status_t fb_sparse_s_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, float alpha,
                             float beta, float *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_d_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, double alpha,
                             double beta, double *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_c_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op,
                             float _Complex alpha, float _Complex beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op,
                             double _Complex alpha, double _Complex beta, double _Complex *C, int ldC);

/* C := alpha * A * B^T + alpha * B * A^T + beta * C  (symmetric rank-2k update).
 * A and B must have identical shapes, and ldC must be at least rows(A). */
FBR_EXPORT fb_status_t fb_sparse_s_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, float alpha,
                              float beta, float *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_d_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, double alpha,
                              double beta, double *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_c_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                              float _Complex alpha, float _Complex beta, float _Complex *C, int ldC);
FBR_EXPORT fb_status_t fb_sparse_z_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                              double _Complex alpha, double _Complex beta, double _Complex *C, int ldC);

/* -------------------------------------------------------------------------
 * STRUCTURED 2:4 SPARSITY (NVIDIA Ampere / AMD CDNA2 acceleration)
 * ------------------------------------------------------------------------- */
/* Create a 2:4 structured sparse matrix (at most 2 non-zeros per 4 elements) */
FBR_EXPORT fb_status_t fb_sparse_structured_create_2_4(fb_sparse_mat_t **out, fb_sparse_mat_t *in);
/* Return compression ratio (always 0.5 for 2:4 structured sparsity) */
FBR_EXPORT float fb_sparse_structured_get_compression_ratio(fb_sparse_mat_t *mat);

/* -------------------------------------------------------------------------
 * HIGH-LEVEL SOLVER OBJECT API
 * Wraps the iterative solvers behind an OOP-like interface for solver reuse.
 * ------------------------------------------------------------------------- */
typedef struct fb_sparse_solver_ctx fb_sparse_solver_ctx_t;

FBR_EXPORT fb_status_t fb_sparse_solver_init(fb_sparse_solver_ctx_t **ctx, fb_sparse_mat_t *A,
                                  int solver_type /* 0=CG, 1=BICGSTAB, 2=GMRES, etc. */);
FBR_EXPORT fb_status_t fb_sparse_solver_set_tol(fb_sparse_solver_ctx_t *ctx, double tol);
FBR_EXPORT fb_status_t fb_sparse_solver_set_maxiter(fb_sparse_solver_ctx_t *ctx, int max_iter);
FBR_EXPORT fb_status_t fb_sparse_solver_set_precond(fb_sparse_solver_ctx_t *ctx, fb_sparse_mat_t *P,
                                         int precond_type /* 0=jacobi, 1=ilu0 */);
FBR_EXPORT fb_status_t fb_sparse_solver_solve(fb_sparse_solver_ctx_t *ctx, void *x, const void *b);
FBR_EXPORT fb_status_t fb_sparse_solver_get_iters(fb_sparse_solver_ctx_t *ctx, int *iters);
FBR_EXPORT fb_status_t fb_sparse_solver_get_residual(fb_sparse_solver_ctx_t *ctx, double *residual);
FBR_EXPORT fb_status_t fb_sparse_solver_destroy(fb_sparse_solver_ctx_t *ctx);

#ifdef __cplusplus
}
#endif

#endif /* FB_SPARSE_H */
