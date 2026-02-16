/**
 * @file blas_l2_cblas_wrappers.c
 * @brief CBLAS C99-compatible wrappers for BLAS Level 2 operations
 *
 * CBLAS (C BLAS) provides a C-friendly interface to BLAS operations:
 * - All parameters passed by value (except arrays)
 * - Character enums instead of char parameters
 * - Function names follow cblas_* convention
 *
 * These thin wrappers forward to the C reference implementations
 */

#include <blas_reference.h>

/* ============================================================================
   GEMV: General Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

void cblas_sgemv(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy) {
    sgemv_ref(trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

void cblas_dgemv(char trans, int m, int n, double alpha, const double *a, int lda, const double *x, int incx,
                 double beta, double *y, int incy) {
    dgemv_ref(trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   GBMV: General Banded Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

void cblas_sgbmv(char trans, int m, int n, int kl, int ku, float alpha, const float *a, int lda, const float *x,
                 int incx, float beta, float *y, int incy) {
    sgbmv_ref(trans, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);
}

void cblas_dgbmv(char trans, int m, int n, int kl, int ku, double alpha, const double *a, int lda, const double *x,
                 int incx, double beta, double *y, int incy) {
    dgbmv_ref(trans, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   SYMV: Symmetric Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

void cblas_ssymv(char uplo, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy) {
    ssymv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

void cblas_dsymv(char uplo, int n, double alpha, const double *a, int lda, const double *x, int incx, double beta,
                 double *y, int incy) {
    dsymv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   GER: General Rank-1 Update (S/D precisions)
   ============================================================================ */

void cblas_sger(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda) {
    sger_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

void cblas_dger(int m, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a, int lda) {
    dger_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

/* ============================================================================
   SYR: Symmetric Rank-1 Update (S/D precisions)
   ============================================================================ */

void cblas_ssyr(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda) {
    ssyr_ref(uplo, n, alpha, x, incx, a, lda);
}

void cblas_dsyr(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda) {
    dsyr_ref(uplo, n, alpha, x, incx, a, lda);
}

/* ============================================================================
   TRMV: Triangular Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

void cblas_strmv(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx) {
    strmv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

void cblas_dtrmv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx) {
    dtrmv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

/* ============================================================================
   TRSV: Triangular Solve (S/D precisions)
   ============================================================================ */

void cblas_strsv(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx) {
    strsv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

void cblas_dtrsv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx) {
    dtrsv_ref(uplo, trans, diag, n, a, lda, x, incx);
}
