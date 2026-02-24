/**
 * fb_sparse.h — Sparse BLAS (Inspector-Executor Interface)
 *
 * Modern format-agnostic API modelled on oneMKL Sparse BLAS.
 * The reference implementation uses CSR format internally.
 * Supported formats: CSR, CSC, COO, DIA, BSR, ELLPACK.
 */
#ifndef FB_SPARSE_H
#define FB_SPARSE_H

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
fb_status_t fb_sparse_s_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   float *values);
fb_status_t fb_sparse_d_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   double *values);
fb_status_t fb_sparse_c_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   float _Complex *values);
fb_status_t fb_sparse_z_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   double _Complex *values);

/* Create from COO (triplet) arrays */
fb_status_t fb_sparse_s_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   float *values);
fb_status_t fb_sparse_d_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   double *values);
fb_status_t fb_sparse_c_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   float _Complex *values);
fb_status_t fb_sparse_z_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   double _Complex *values);

/* Create from BSR (block-CSR) arrays */
fb_status_t fb_sparse_s_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, float *values);
fb_status_t fb_sparse_d_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, double *values);

/* Set analysis hints (for backend optimizations) */
fb_status_t fb_sparse_set_mv_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int expected_calls);
fb_status_t fb_sparse_set_mm_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, int expected_calls);
fb_status_t fb_sparse_set_sv_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                                  fb_sparse_diag_type_t diag, int expected_calls);

/* Optimize (analysis + reordering; no-op in reference, validates structure) */
fb_status_t fb_sparse_optimize(fb_sparse_mat_t *mat);

/* Export back to user format */
fb_status_t fb_sparse_export_csr_s(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                                   float **values);
fb_status_t fb_sparse_export_csr_d(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                                   double **values);
/* Generic export (any dtype; values pointer is void*) */
fb_status_t fb_sparse_export(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                             void **values);

/* Matrix property queries */
fb_status_t fb_sparse_get_size(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz);
fb_status_t fb_sparse_get_format(fb_sparse_mat_t *mat, int *format_out);

/* Destroy handle */
void fb_sparse_destroy(fb_sparse_mat_t *mat);

/* -------------------------------------------------------------------------
 * EXECUTOR PHASE — Sparse Matrix-Vector (SpMV) (~16 ops per precision = ~32)
 * y := alpha * op(A) * x + beta * y
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_s_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, float alpha, const float *x, float beta,
                           float *y);
fb_status_t fb_sparse_d_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, double alpha, const double *x, double beta,
                           double *y);
fb_status_t fb_sparse_c_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, float _Complex alpha,
                           const float _Complex *x, float _Complex beta, float _Complex *y);
fb_status_t fb_sparse_z_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, double _Complex alpha,
                           const double _Complex *x, double _Complex beta, double _Complex *y);

/* SpMM: C := alpha * op(A) * B + beta * C (dense B, C) */
fb_status_t fb_sparse_s_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, float alpha, const float *B,
                           int ldB, float beta, float *C, int ldC);
fb_status_t fb_sparse_d_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, double alpha, const double *B,
                           int ldB, double beta, double *C, int ldC);
fb_status_t fb_sparse_c_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, float _Complex alpha,
                           const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC);
fb_status_t fb_sparse_z_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, double _Complex alpha,
                           const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC);

/* SpSV: sparse triangular solve op(A)*x = alpha*y, output in x */
fb_status_t fb_sparse_s_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, float alpha, const float *y, float *x);
fb_status_t fb_sparse_d_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, double alpha, const double *y, double *x);
fb_status_t fb_sparse_c_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, float _Complex alpha, const float _Complex *y,
                           float _Complex *x);
fb_status_t fb_sparse_z_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, double _Complex alpha, const double _Complex *y,
                           double _Complex *x);

/* SpSM: sparse triangular matrix-matrix solve */
fb_status_t fb_sparse_s_sm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, float alpha, const float *B, int ldB, float *X,
                           int ldX);
fb_status_t fb_sparse_d_sm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, double alpha, const double *B, int ldB, double *X,
                           int ldX);

/* -------------------------------------------------------------------------
 * UTILITY — Format conversion
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_coo_to_csr(int rows, int nnz, const int *row_ind, const int *col_ind, int *row_ptr_out);
fb_status_t fb_sparse_csr_to_coo(int rows, const int *row_ptr, int nnz, int *row_ind_out);

/* -------------------------------------------------------------------------
 * ITERATIVE SOLVERS — Built on SpMV
 * (~30 ops: cg, bicgstab, gmres, pcg + precond variants × s/d = ~32 total,
 *  but most preconditioners are in fb_sparse_precond.h / Section Tier 2)
 * ------------------------------------------------------------------------- */
typedef int (*fb_sparse_mv_func)(void *context, const void *x, void *y); /* y := A*x, user-provided */

fb_status_t fb_sparse_cg_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol, int *iters_out,
                           float *resid_out);
fb_status_t fb_sparse_cg_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                           int *iters_out, double *resid_out);
fb_status_t fb_sparse_bicgstab_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                                 int *iters_out, float *resid_out);
fb_status_t fb_sparse_bicgstab_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                                 int *iters_out, double *resid_out);
fb_status_t fb_sparse_gmres_s(fb_sparse_mat_t *A, int n, int restart, float *x, const float *b, int max_iter, float tol,
                              int *iters_out, float *resid_out);
fb_status_t fb_sparse_gmres_d(fb_sparse_mat_t *A, int n, int restart, double *x, const double *b, int max_iter,
                              double tol, int *iters_out, double *resid_out);

/* Additional iterative solvers */
fb_status_t fb_sparse_bicg_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                             int *iters_out, float *resid_out);
fb_status_t fb_sparse_bicg_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                             int *iters_out, double *resid_out);

fb_status_t fb_sparse_minres_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                               int *iters_out, float *resid_out);
fb_status_t fb_sparse_minres_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                               int *iters_out, double *resid_out);

fb_status_t fb_sparse_qmr_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                            int *iters_out, float *resid_out);
fb_status_t fb_sparse_qmr_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                            int *iters_out, double *resid_out);

fb_status_t fb_sparse_tfqmr_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                              int *iters_out, float *resid_out);
fb_status_t fb_sparse_tfqmr_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                              int *iters_out, double *resid_out);

/* Flexible GMRES (allows variable preconditioner) */
fb_status_t fb_sparse_fgmres_s(fb_sparse_mat_t *A, int n, int restart, float *x, const float *b, int max_iter,
                               float tol, int *iters_out, float *resid_out);
fb_status_t fb_sparse_fgmres_d(fb_sparse_mat_t *A, int n, int restart, double *x, const double *b, int max_iter,
                               double tol, int *iters_out, double *resid_out);

/* -------------------------------------------------------------------------
 * HERMITIAN SPARSE OPERATIONS (complex only)
 * SpHMV: y := alpha * A_hermitian * x + beta * y
 * SpHMM: C := alpha * A_hermitian * B + beta * C
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_c_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float _Complex alpha,
                              const float _Complex *x, float _Complex beta, float _Complex *y);
fb_status_t fb_sparse_z_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double _Complex alpha,
                              const double _Complex *x, double _Complex beta, double _Complex *y);

fb_status_t fb_sparse_c_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float _Complex alpha,
                              const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC);
fb_status_t fb_sparse_z_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double _Complex alpha,
                              const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC);

/* -------------------------------------------------------------------------
 * SPARSE MATRIX ADDITION: C = alpha*A + beta*B
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_add_s(fb_sparse_mat_t **C_out, float alpha, fb_sparse_mat_t *A, float beta, fb_sparse_mat_t *B);
fb_status_t fb_sparse_add_d(fb_sparse_mat_t **C_out, double alpha, fb_sparse_mat_t *A, double beta, fb_sparse_mat_t *B);

/* -------------------------------------------------------------------------
 * TRIANGULAR SOLVE aliases (spec names: fb_sparse_trsv / fb_sparse_trsm)
 * The precision-specific names fb_sparse_{s,d,c,z}_sv / _sm are the primary
 * implementations; these aliases forward to them.
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_s_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, float alpha, const float *y, float *x);
fb_status_t fb_sparse_d_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, double alpha, const double *y, double *x);
fb_status_t fb_sparse_c_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, float _Complex alpha, const float _Complex *y,
                             float _Complex *x);
fb_status_t fb_sparse_z_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, double _Complex alpha, const double _Complex *y,
                             double _Complex *x);

fb_status_t fb_sparse_s_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, float alpha, const float *B, int ldB, float *X,
                             int ldX);
fb_status_t fb_sparse_d_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                             fb_sparse_diag_type_t diag, int n_cols, double alpha, const double *B, int ldB, double *X,
                             int ldX);

/* -------------------------------------------------------------------------
 * PRECONDITIONER APPLY: y := P^{-1} * x
 * (Reference: diagonal (Jacobi) preconditioner built from mat diagonal)
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_precond_apply_s(fb_sparse_mat_t *mat, const float *x, float *y);
fb_status_t fb_sparse_precond_apply_d(fb_sparse_mat_t *mat, const double *x, double *y);

/* -------------------------------------------------------------------------
 * 2:4 STRUCTURED SPARSITY PRUNING
 * Prunes matrix to have at most 2 non-zeros per each group of 4 elements
 * (keeps the 2 largest |values| per group of 4 consecutive in a row).
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_prune_to_2_4_s(fb_sparse_mat_t **out, fb_sparse_mat_t *in);
fb_status_t fb_sparse_prune_to_2_4_d(fb_sparse_mat_t **out, fb_sparse_mat_t *in);

/* -------------------------------------------------------------------------
 * MATRIX METADATA SETTERS  (hints/attributes; no-op in reference impl)
 * ------------------------------------------------------------------------- */
typedef enum {
    FB_SPARSE_MATRIX_GENERAL,
    FB_SPARSE_MATRIX_SYMMETRIC,
    FB_SPARSE_MATRIX_HERMITIAN,
    FB_SPARSE_MATRIX_TRIANGULAR
} fb_sparse_matrix_type_t;

fb_status_t fb_sparse_set_diag_type(fb_sparse_mat_t *mat, fb_sparse_diag_type_t diag_type);
fb_status_t fb_sparse_set_fill_mode(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill_mode);
fb_status_t fb_sparse_set_matrix_type(fb_sparse_mat_t *mat, fb_sparse_matrix_type_t matrix_type);

/* -------------------------------------------------------------------------
 * MATRIX COPY AND FORMAT CONVERSION
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_copy(fb_sparse_mat_t **dst, fb_sparse_mat_t *src);
/* Convert (creates a new matrix in the requested format; reference always uses CSR internally) */
fb_status_t fb_sparse_convert_csr(fb_sparse_mat_t **dst, fb_sparse_mat_t *src);
fb_status_t fb_sparse_convert_coo(fb_sparse_mat_t **dst, fb_sparse_mat_t *src);
fb_status_t fb_sparse_convert_bsr(fb_sparse_mat_t **dst, fb_sparse_mat_t *src, int block_size);
/* CSC format creator */
fb_status_t fb_sparse_s_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   float *values);
fb_status_t fb_sparse_d_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   double *values);

/* -------------------------------------------------------------------------
 * GENERIC PRECISION DISPATCH WRAPPERS (spec names without precision prefix)
 * Dispatches to precison-specific {s,d,c,z} variant based on matrix dtype.
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_spmv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, const void *alpha, const void *x,
                           const void *beta, void *y);
fb_status_t fb_sparse_spmm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, const void *alpha, const void *B,
                           int ldB, const void *beta, void *C, int ldC);

/* -------------------------------------------------------------------------
 * APPENDIX GENERIC ALIASES (precision-dispatch wrappers)
 * dtype values for create_*: 0=float, 1=double, 2=complex float, 3=complex double
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_create_csr(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *row_ptr,
                                 int *col_ind, void *values);
fb_status_t fb_sparse_create_coo(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *row_ind,
                                 int *col_ind, void *values);
fb_status_t fb_sparse_create_csc(fb_sparse_mat_t **mat, int dtype, int rows, int cols, int nnz, int *col_ptr,
                                 int *row_ind, void *values);
fb_status_t fb_sparse_create_bsr(fb_sparse_mat_t **mat, int dtype, int block_rows, int block_cols, int nnzb,
                                 int block_size, int *row_ptr, int *col_ind, void *values);

fb_status_t fb_sparse_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, const void *alpha, const void *x,
                         const void *beta, void *y);
fb_status_t fb_sparse_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, const void *alpha, const void *B,
                         int ldB, const void *beta, void *C, int ldC);
fb_status_t fb_sparse_trsv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, const void *alpha, const void *y, void *x);
fb_status_t fb_sparse_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, const void *alpha, const void *B, int ldB, void *X,
                           int ldX);

fb_status_t fb_sparse_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, const void *alpha, const void *x,
                           const void *beta, void *y);
fb_status_t fb_sparse_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, const void *alpha,
                           const void *B, int ldB, const void *beta, void *C, int ldC);
fb_status_t fb_sparse_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, const void *alpha,
                           const void *beta, void *C, int ldC);
fb_status_t fb_sparse_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, const void *alpha,
                            const void *beta, void *C, int ldC);
fb_status_t fb_sparse_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, const void *alpha, const void *x,
                            const void *beta, void *y);
fb_status_t fb_sparse_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, const void *alpha,
                            const void *B, int ldB, const void *beta, void *C, int ldC);

fb_status_t fb_sparse_add(fb_sparse_mat_t **C_out, const void *alpha, fb_sparse_mat_t *A, const void *beta,
                          fb_sparse_mat_t *B);
fb_status_t fb_sparse_prune_to_2_4(fb_sparse_mat_t **out, fb_sparse_mat_t *in);

fb_status_t fb_sparse_cg(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                         int *iters_out, double *resid_out);
fb_status_t fb_sparse_bicg(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                           int *iters_out, double *resid_out);
fb_status_t fb_sparse_bicgstab(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                               int *iters_out, double *resid_out);
fb_status_t fb_sparse_gmres(fb_sparse_mat_t *A, int n, int restart, void *x, const void *b, int max_iter, double tol,
                            int *iters_out, double *resid_out);
fb_status_t fb_sparse_fgmres(fb_sparse_mat_t *A, int n, int restart, void *x, const void *b, int max_iter,
                             double tol, int *iters_out, double *resid_out);
fb_status_t fb_sparse_minres(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                             int *iters_out, double *resid_out);
fb_status_t fb_sparse_qmr(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                          int *iters_out, double *resid_out);
fb_status_t fb_sparse_tfqmr(fb_sparse_mat_t *A, int n, void *x, const void *b, int max_iter, double tol,
                            int *iters_out, double *resid_out);

fb_status_t fb_sparse_precond_apply(fb_sparse_mat_t *mat, const void *x, void *y);
fb_status_t fb_sparse_precond_gs(fb_sparse_mat_t *mat, const void *x, void *y);
fb_status_t fb_sparse_precond_trsv_lower(fb_sparse_mat_t *mat, const void *y, void *x);
fb_status_t fb_sparse_precond_jacobi_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A);
fb_status_t fb_sparse_precond_ilu0_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A);
fb_status_t fb_sparse_precond_ilup_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A, int level);
fb_status_t fb_sparse_precond_ic0_create(fb_sparse_mat_t **P, fb_sparse_mat_t *A);

/* -------------------------------------------------------------------------
 * SYMMETRIC SPARSE OPERATIONS
 * Symmetric SpMV/SpMM: treats stored lower/upper triangle as full symmetric.
 * Symmetric rank-k update: C := alpha*A*A^T + beta*C  (SpSYRK reference)
 * ------------------------------------------------------------------------- */
fb_status_t fb_sparse_s_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float alpha, const float *x, float beta,
                             float *y);
fb_status_t fb_sparse_d_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double alpha, const double *x,
                             double beta, double *y);

fb_status_t fb_sparse_s_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float alpha, const float *B,
                             int ldB, float beta, float *C, int ldC);
fb_status_t fb_sparse_d_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double alpha,
                             const double *B, int ldB, double beta, double *C, int ldC);

/* Dense output C := alpha * A * A^T + beta * C  where A is n×k sparse, C is n×n dense */
fb_status_t fb_sparse_s_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, float alpha,
                             float beta, float *C, int ldC);
fb_status_t fb_sparse_d_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, double alpha,
                             double beta, double *C, int ldC);

/* C := alpha * A * B^T + alpha * B * A^T + beta * C  (symmetric rank-2k update) */
fb_status_t fb_sparse_s_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, float alpha,
                              float beta, float *C, int ldC);
fb_status_t fb_sparse_d_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, double alpha,
                              double beta, double *C, int ldC);

/* -------------------------------------------------------------------------
 * STRUCTURED 2:4 SPARSITY (NVIDIA Ampere / AMD CDNA2 acceleration)
 * ------------------------------------------------------------------------- */
/* Create a 2:4 structured sparse matrix (at most 2 non-zeros per 4 elements) */
fb_status_t fb_sparse_structured_create_2_4(fb_sparse_mat_t **out, fb_sparse_mat_t *in);
/* Return compression ratio (always 0.5 for 2:4 structured sparsity) */
float fb_sparse_structured_get_compression_ratio(fb_sparse_mat_t *mat);

/* -------------------------------------------------------------------------
 * HIGH-LEVEL SOLVER OBJECT API
 * Wraps the iterative solvers behind an OOP-like interface for solver reuse.
 * ------------------------------------------------------------------------- */
typedef struct fb_sparse_solver_ctx fb_sparse_solver_ctx_t;

fb_status_t fb_sparse_solver_init(fb_sparse_solver_ctx_t **ctx, fb_sparse_mat_t *A,
                                  int solver_type /* 0=CG, 1=BICGSTAB, 2=GMRES, etc. */);
fb_status_t fb_sparse_solver_set_tol(fb_sparse_solver_ctx_t *ctx, double tol);
fb_status_t fb_sparse_solver_set_maxiter(fb_sparse_solver_ctx_t *ctx, int max_iter);
fb_status_t fb_sparse_solver_set_precond(fb_sparse_solver_ctx_t *ctx, fb_sparse_mat_t *P,
                                         int precond_type /* 0=jacobi, 1=ilu0 */);
fb_status_t fb_sparse_solver_solve(fb_sparse_solver_ctx_t *ctx, void *x, const void *b);
fb_status_t fb_sparse_solver_get_iters(fb_sparse_solver_ctx_t *ctx, int *iters);
fb_status_t fb_sparse_solver_get_residual(fb_sparse_solver_ctx_t *ctx, double *residual);
fb_status_t fb_sparse_solver_destroy(fb_sparse_solver_ctx_t *ctx);

#ifdef __cplusplus
}
#endif

#endif /* FB_SPARSE_H */
