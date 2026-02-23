/**
 * @file blas_l3_fortran_wrappers.c
 * @brief Fortran-compatible wrappers for BLAS Level 3 operations
 *
 * These wrappers provide the Fortran calling convention (all arguments by pointer,
 * trailing underscore in symbol name) for BLAS Level 3 routines.
 */

#include <blas_reference.h>

/* -------------------------------------------------------------------------
 * SGEMM - Single precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void sgemm_(char *transa, char *transb, int *m, int *n, int *k,
            float *alpha, const float *a, int *lda,
            const float *b, int *ldb,
            float *beta, float *c, int *ldc) {
    sgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DSYMM - Double precision symmetric matrix multiply
 * C := alpha*A*B + beta*C  or  C := alpha*B*A + beta*C
 * ------------------------------------------------------------------------- */
void dsymm_(char *side, char *uplo, int *m, int *n,
            double *alpha, const double *a, int *lda,
            const double *b, int *ldb,
            double *beta, double *c, int *ldc) {
    dsymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * SSYMM - Single precision symmetric matrix multiply
 * ------------------------------------------------------------------------- */
void ssymm_(char *side, char *uplo, int *m, int *n,
            float *alpha, const float *a, int *lda,
            const float *b, int *ldb,
            float *beta, float *c, int *ldc) {
    ssymm_ref(*side, *uplo, *m, *n, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DSYRK - Double precision symmetric rank-k update
 * C := alpha*A*A^T + beta*C  or  C := alpha*A^T*A + beta*C
 * ------------------------------------------------------------------------- */
void dsyrk_(char *uplo, char *trans, int *n, int *k,
            double *alpha, const double *a, int *lda,
            double *beta, double *c, int *ldc) {
    dsyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * SSYRK - Single precision symmetric rank-k update
 * ------------------------------------------------------------------------- */
void ssyrk_(char *uplo, char *trans, int *n, int *k,
            float *alpha, const float *a, int *lda,
            float *beta, float *c, int *ldc) {
    ssyrk_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DTRMM - Double precision triangular matrix multiply
 * B := alpha*op(A)*B  or  B := alpha*B*op(A)
 * ------------------------------------------------------------------------- */
void dtrmm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb) {
    dtrmm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * STRMM - Single precision triangular matrix multiply
 * ------------------------------------------------------------------------- */
void strmm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb) {
    strmm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * DTRSM - Double precision triangular solve with multiple RHS
 * Solves op(A)*X = alpha*B  or  X*op(A) = alpha*B
 * ------------------------------------------------------------------------- */
void dtrsm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb) {
    dtrsm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * STRSM - Single precision triangular solve with multiple RHS
 * ------------------------------------------------------------------------- */
void strsm_(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb) {
    strsm_ref(*side, *uplo, *transa, *diag, *m, *n, *alpha, a, *lda, b, *ldb);
}

/* -------------------------------------------------------------------------
 * DGEMM - Double precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void dgemm_(char *transa, char *transb, int *m, int *n, int *k,
            double *alpha, const double *a, int *lda,
            const double *b, int *ldb,
            double *beta, double *c, int *ldc) {
    dgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * DSYR2K - Double precision symmetric rank-2k update
 * C := alpha*A*B^T + alpha*B*A^T + beta*C  (or with transposes)
 * ------------------------------------------------------------------------- */
void dsyr2k_(char *uplo, char *trans, int *n, int *k,
             double *alpha, const double *a, int *lda,
             const double *b, int *ldb,
             double *beta, double *c, int *ldc) {
    dsyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * SSYR2K - Single precision symmetric rank-2k update
 * ------------------------------------------------------------------------- */
void ssyr2k_(char *uplo, char *trans, int *n, int *k,
             float *alpha, const float *a, int *lda,
             const float *b, int *ldb,
             float *beta, float *c, int *ldc) {
    ssyr2k_ref(*uplo, *trans, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * CGEMM - Complex single precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void cgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float _Complex *alpha,
            const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *beta,
            float _Complex *c, int *ldc) {
    cgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

/* -------------------------------------------------------------------------
 * ZGEMM - Complex double precision general matrix multiply
 * C := alpha*op(A)*op(B) + beta*C
 * ------------------------------------------------------------------------- */
void zgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double _Complex *alpha,
            const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *beta,
            double _Complex *c, int *ldc) {
    zgemm_ref(*transa, *transb, *m, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}
