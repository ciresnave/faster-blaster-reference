/**
 * @file blas_l2_cblas_wrappers.c
 * @brief CBLAS C23-compliant wrappers for BLAS Level 2 operations
 *
 * CBLAS (C BLAS) provides a C-friendly interface to BLAS operations:
 * - All parameters passed by value (except arrays)
 * - Character parameters for options (TRANS, UPLO, DIAG)
 * - Function names follow cblas_* convention
 *
 * Supports all four precisions:
 * - S: Single precision (float)
 * - D: Double precision (double)
 * - C: Complex single precision (float _Complex)
 * - Z: Complex double precision (double _Complex)
 *
 * These thin wrappers forward to the C reference implementations
 */

#include <blas_reference.h>
#include <blas_complex.h>

/* ============================================================================
   GEMV: General Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_sgemv(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy) {
    sgemv_ref(trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dgemv(char trans, int m, int n, double alpha, const double *a, int lda, const double *x, int incx,
                 double beta, double *y, int incy) {
    dgemv_ref(trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   GBMV: General Banded Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_sgbmv(char trans, int m, int n, int kl, int ku, float alpha, const float *a, int lda, const float *x,
                 int incx, float beta, float *y, int incy) {
    sgbmv_ref(trans, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dgbmv(char trans, int m, int n, int kl, int ku, double alpha, const double *a, int lda, const double *x,
                 int incx, double beta, double *y, int incy) {
    dgbmv_ref(trans, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   SYMV: Symmetric Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_ssymv(char uplo, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy) {
    ssymv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dsymv(char uplo, int n, double alpha, const double *a, int lda, const double *x, int incx, double beta,
                 double *y, int incy) {
    dsymv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   GER: General Rank-1 Update (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_sger(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda) {
    sger_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_dger(int m, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a, int lda) {
    dger_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

/* ============================================================================
   SYR: Symmetric Rank-1 Update (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_ssyr(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda) {
    ssyr_ref(uplo, n, alpha, x, incx, a, lda);
}

FBR_EXPORT void cblas_dsyr(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda) {
    dsyr_ref(uplo, n, alpha, x, incx, a, lda);
}

/* ============================================================================
   TRMV: Triangular Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_strmv(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx) {
    strmv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

FBR_EXPORT void cblas_dtrmv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx) {
    dtrmv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

/* ============================================================================
   TRSV: Triangular Solve (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_strsv(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx) {
    strsv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

FBR_EXPORT void cblas_dtrsv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx) {
    dtrsv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

/* ============================================================================
   GEMV: General Matrix-Vector Multiply (C/Z precisions - Complex)
   ============================================================================ */

FBR_EXPORT void cblas_cgemv(char trans, int m, int n, float_complex alpha, const float_complex *a, int lda,
                 const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    cgemv_ref(trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zgemv(char trans, int m, int n, double_complex alpha, const double_complex *a, int lda,
                 const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    zgemv_ref(trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   GBMV: General Banded Matrix-Vector Multiply (C/Z precisions - Complex)
   ============================================================================ */

FBR_EXPORT void cblas_cgbmv(char trans, int m, int n, int kl, int ku, float_complex alpha, const float_complex *a, int lda,
                 const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    cgbmv_ref(trans, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zgbmv(char trans, int m, int n, int kl, int ku, double_complex alpha, const double_complex *a, int lda,
                 const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    zgbmv_ref(trans, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   HEMV: Hermitian Matrix-Vector Multiply (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_chemv(char uplo, int n, float_complex alpha, const float_complex *a, int lda, const float_complex *x,
                 int incx, float_complex beta, float_complex *y, int incy) {
    chemv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zhemv(char uplo, int n, double_complex alpha, const double_complex *a, int lda, const double_complex *x,
                 int incx, double_complex beta, double_complex *y, int incy) {
    zhemv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   GERU/GERC: General Rank-1 Update (C/Z precisions - Complex only)
   GERU: unconjugated, GERC: conjugated
   ============================================================================ */

FBR_EXPORT void cblas_cgeru(int m, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda) {
    cgeru_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_cgerc(int m, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda) {
    cgerc_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_zgeru(int m, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda) {
    zgeru_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_zgerc(int m, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda) {
    zgerc_ref(m, n, alpha, x, incx, y, incy, a, lda);
}

/* ============================================================================
   HER: Hermitian Rank-1 Update (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_cher(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *a, int lda) {
    cher_ref(uplo, n, alpha, x, incx, a, lda);
}

FBR_EXPORT void cblas_zher(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *a, int lda) {
    zher_ref(uplo, n, alpha, x, incx, a, lda);
}

/* ============================================================================
   TRMV: Triangular Matrix-Vector Multiply (C/Z precisions - Complex)
   ============================================================================ */

FBR_EXPORT void cblas_ctrmv(char uplo, char trans, char diag, int n, const float_complex *a, int lda, float_complex *x,
                 int incx) {
    ctrmv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

FBR_EXPORT void cblas_ztrmv(char uplo, char trans, char diag, int n, const double_complex *a, int lda, double_complex *x,
                 int incx) {
    ztrmv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

/* ============================================================================
   TRSV: Triangular System Solve (C/Z precisions - Complex)
   ============================================================================ */

FBR_EXPORT void cblas_ctrsv(char uplo, char trans, char diag, int n, const float_complex *a, int lda, float_complex *x,
                 int incx) {
    ctrsv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

FBR_EXPORT void cblas_ztrsv(char uplo, char trans, char diag, int n, const double_complex *a, int lda, double_complex *x,
                 int incx) {
    ztrsv_ref(uplo, trans, diag, n, a, lda, x, incx);
}

/* ============================================================================
   SYR2: Symmetric Rank-2 Update (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_ssyr2(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a,
                 int lda) {
    ssyr2_ref(uplo, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_dsyr2(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                 int lda) {
    dsyr2_ref(uplo, n, alpha, x, incx, y, incy, a, lda);
}

/* ============================================================================
   HER2: Hermitian Rank-2 Update (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_cher2(char uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda) {
    cher2_ref(uplo, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_zher2(char uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda) {
    zher2_ref(uplo, n, alpha, x, incx, y, incy, a, lda);
}

/* ============================================================================
   SPMV: Symmetric Packed Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_sspmv(char uplo, int n, float alpha, const float *ap, const float *x, int incx, float beta, float *y,
                 int incy) {
    sspmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dspmv(char uplo, int n, double alpha, const double *ap, const double *x, int incx, double beta, double *y,
                 int incy) {
    dspmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

/* ============================================================================
   HPMV: Hermitian Packed Matrix-Vector Multiply (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_chpmv(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x, int incx,
                 float_complex beta, float_complex *y, int incy) {
    chpmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zhpmv(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x, int incx,
                 double_complex beta, double_complex *y, int incy) {
    zhpmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

/* ============================================================================
   SPR: Symmetric Packed Rank-1 Update (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_sspr(char uplo, int n, float alpha, const float *x, int incx, float *ap) {
    sspr_ref(uplo, n, alpha, x, incx, ap);
}

FBR_EXPORT void cblas_dspr(char uplo, int n, double alpha, const double *x, int incx, double *ap) {
    dspr_ref(uplo, n, alpha, x, incx, ap);
}

/* ============================================================================
   HPR: Hermitian Packed Rank-1 Update (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_chpr(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *ap) {
    chpr_ref(uplo, n, alpha, x, incx, ap);
}

FBR_EXPORT void cblas_zhpr(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *ap) {
    zhpr_ref(uplo, n, alpha, x, incx, ap);
}

/* ============================================================================
   SPR2: Symmetric Packed Rank-2 Update (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_sspr2(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy, float *ap) {
    sspr2_ref(uplo, n, alpha, x, incx, y, incy, ap);
}

FBR_EXPORT void cblas_dspr2(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy, double *ap) {
    dspr2_ref(uplo, n, alpha, x, incx, y, incy, ap);
}

/* ============================================================================
   HPR2: Hermitian Packed Rank-2 Update (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_chpr2(char uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *ap) {
    chpr2_ref(uplo, n, alpha, x, incx, y, incy, ap);
}

FBR_EXPORT void cblas_zhpr2(char uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *ap) {
    zhpr2_ref(uplo, n, alpha, x, incx, y, incy, ap);
}

/* ============================================================================
   SBMV: Symmetric Banded Matrix-Vector Multiply (S/D precisions)
   ============================================================================ */

FBR_EXPORT void cblas_ssbmv(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy) {
    ssbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dsbmv(char uplo, int n, int k, double alpha, const double *a, int lda, const double *x, int incx,
                 double beta, double *y, int incy) {
    dsbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   SBMV: Symmetric Banded Matrix-Vector Multiply (C/Z precisions - Complex symmetric)
   ============================================================================ */

FBR_EXPORT void cblas_csbmv(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda, const float_complex *x,
                 int incx, float_complex beta, float_complex *y, int incy) {
    csbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zsbmv(char uplo, int n, int k, double_complex alpha, const double_complex *a, int lda,
                 const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    zsbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   HBMV: Hermitian Banded Matrix-Vector Multiply (C/Z precisions - Complex only)
   ============================================================================ */

FBR_EXPORT void cblas_chbmv(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                 const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    chbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zhbmv(char uplo, int n, int k, double_complex alpha, const double_complex *a, int lda,
                 const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    zhbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   TBMV: Triangular Banded Matrix-Vector Multiply (S/D/C/Z precisions)
   ============================================================================ */

FBR_EXPORT void cblas_stbmv(char uplo, char trans, char diag, int n, int k, const float *a, int lda, float *x, int incx) {
    stbmv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

FBR_EXPORT void cblas_dtbmv(char uplo, char trans, char diag, int n, int k, const double *a, int lda, double *x, int incx) {
    dtbmv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

FBR_EXPORT void cblas_ctbmv(char uplo, char trans, char diag, int n, int k, const float_complex *a, int lda, float_complex *x,
                 int incx) {
    ctbmv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

FBR_EXPORT void cblas_ztbmv(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda, double_complex *x,
                 int incx) {
    ztbmv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

/* ============================================================================
   TBSV: Triangular Banded Solve (S/D/C/Z precisions)
   ============================================================================ */

FBR_EXPORT void cblas_stbsv(char uplo, char trans, char diag, int n, int k, const float *a, int lda, float *x, int incx) {
    stbsv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

FBR_EXPORT void cblas_dtbsv(char uplo, char trans, char diag, int n, int k, const double *a, int lda, double *x, int incx) {
    dtbsv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

FBR_EXPORT void cblas_ctbsv(char uplo, char trans, char diag, int n, int k, const float_complex *a, int lda, float_complex *x,
                 int incx) {
    ctbsv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

FBR_EXPORT void cblas_ztbsv(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda, double_complex *x,
                 int incx) {
    ztbsv_ref(uplo, trans, diag, n, k, a, lda, x, incx);
}

/* ============================================================================
   TPMV: Triangular Packed Matrix-Vector Multiply (S/D/C/Z precisions)
   ============================================================================ */

FBR_EXPORT void cblas_stpmv(char uplo, char trans, char diag, int n, const float *ap, float *x, int incx) {
    stpmv_ref(uplo, trans, diag, n, ap, x, incx);
}

FBR_EXPORT void cblas_dtpmv(char uplo, char trans, char diag, int n, const double *ap, double *x, int incx) {
    dtpmv_ref(uplo, trans, diag, n, ap, x, incx);
}

FBR_EXPORT void cblas_ctpmv(char uplo, char trans, char diag, int n, const float_complex *ap, float_complex *x, int incx) {
    ctpmv_ref(uplo, trans, diag, n, ap, x, incx);
}

FBR_EXPORT void cblas_ztpmv(char uplo, char trans, char diag, int n, const double_complex *ap, double_complex *x, int incx) {
    ztpmv_ref(uplo, trans, diag, n, ap, x, incx);
}

/* ============================================================================
   TPSV: Triangular Packed Solve (S/D/C/Z precisions)
   ============================================================================ */

FBR_EXPORT void cblas_stpsv(char uplo, char trans, char diag, int n, const float *ap, float *x, int incx) {
    stpsv_ref(uplo, trans, diag, n, ap, x, incx);
}

FBR_EXPORT void cblas_dtpsv(char uplo, char trans, char diag, int n, const double *ap, double *x, int incx) {
    dtpsv_ref(uplo, trans, diag, n, ap, x, incx);
}

FBR_EXPORT void cblas_ctpsv(char uplo, char trans, char diag, int n, const float_complex *ap, float_complex *x, int incx) {
    ctpsv_ref(uplo, trans, diag, n, ap, x, incx);
}

FBR_EXPORT void cblas_ztpsv(char uplo, char trans, char diag, int n, const double_complex *ap, double_complex *x, int incx) {
    ztpsv_ref(uplo, trans, diag, n, ap, x, incx);
}

/* ============================================================================
   CSYMV/ZSYMV: Complex Symmetric Matrix-Vector Multiply (C/Z precisions only)
   Note: Distinct from CHEMV/ZHEMV (Hermitian is conjugate-transpose)
   ============================================================================ */

FBR_EXPORT void cblas_csymv(char uplo, int n, float_complex alpha, const float_complex *a, int lda, const float_complex *x,
                 int incx, float_complex beta, float_complex *y, int incy) {
    csymv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zsymv(char uplo, int n, double_complex alpha, const double_complex *a, int lda, const double_complex *x,
                 int incx, double_complex beta, double_complex *y, int incy) {
    zsymv_ref(uplo, n, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   CSYR/ZSYR: Complex Symmetric Rank-1 Update (C/Z precisions only)
   Note: Distinct from CHER/ZHER (Hermitian, which uses conjugate)
   ============================================================================ */

FBR_EXPORT void cblas_csyr(char uplo, int n, float_complex alpha, const float_complex *x, int incx, float_complex *a, int lda) {
    csyr_ref(uplo, n, alpha, x, incx, a, lda);
}

FBR_EXPORT void cblas_zsyr(char uplo, int n, double_complex alpha, const double_complex *x, int incx, double_complex *a, int lda) {
    zsyr_ref(uplo, n, alpha, x, incx, a, lda);
}

/* ============================================================================
   CSYR2/ZSYR2: Complex Symmetric Rank-2 Update (C/Z precisions only)
   Note: Distinct from CHER2/ZHER2 (Hermitian rank-2)
   ============================================================================ */

FBR_EXPORT void cblas_csyr2(char uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda) {
    csyr2_ref(uplo, n, alpha, x, incx, y, incy, a, lda);
}

FBR_EXPORT void cblas_zsyr2(char uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda) {
    zsyr2_ref(uplo, n, alpha, x, incx, y, incy, a, lda);
}

/* ============================================================================
   CSPMV/ZSPMV: Complex Symmetric Packed Matrix-Vector Multiply (C/Z precisions only)
   ============================================================================ */

FBR_EXPORT void cblas_cspmv(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x, int incx,
                 float_complex beta, float_complex *y, int incy) {
    cspmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zspmv(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x, int incx,
                 double_complex beta, double_complex *y, int incy) {
    zspmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

/* ============================================================================
   SHBMV/DHBMV: Symmetric (Real) Hermitian-like Banded Matrix-Vector (S/D precisions)
   Symmetric banded for real precisions - alias for consistency with SBMV naming
   ============================================================================ */

FBR_EXPORT void cblas_shbmv(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy) {
    ssbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dhbmv(char uplo, int n, int k, double alpha, const double *a, int lda, const double *x, int incx,
                 double beta, double *y, int incy) {
    dsbmv_ref(uplo, n, k, alpha, a, lda, x, incx, beta, y, incy);
}

/* ============================================================================
   SHPMV/DHPMV: Symmetric (Real) Hermitian-like Packed Matrix-Vector (S/D precisions)
   Symmetric packed for real precisions - alias for consistency with SPMV naming
   ============================================================================ */

FBR_EXPORT void cblas_shpmv(char uplo, int n, float alpha, const float *ap, const float *x, int incx, float beta, float *y,
                 int incy) {
    sspmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_dhpmv(char uplo, int n, double alpha, const double *ap, const double *x, int incx, double beta, double *y,
                 int incy) {
    dspmv_ref(uplo, n, alpha, ap, x, incx, beta, y, incy);
}

