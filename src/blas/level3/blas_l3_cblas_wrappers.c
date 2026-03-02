/**
 * @file blas_l3_cblas_wrappers.c
 * @brief CBLAS C23-compliant wrappers for BLAS Level 3 operations
 *
 * CBLAS (C BLAS) provides a C-friendly interface to BLAS operations:
 * - All scalar parameters passed by value (except arrays)
 * - Character parameters for options (SIDE, UPLO, TRANS, DIAG)
 * - Function names follow cblas_* convention
 *
 * Supports all four precisions:
 * - S: Single precision (float)
 * - D: Double precision (double)
 * - C: Complex single precision (float _Complex)
 * - Z: Complex double precision (double _Complex)
 *
 * These thin wrappers forward directly to the C reference implementations.
 */

#include <blas_reference.h>
#include <blas_complex.h>

/* ============================================================================
   GEMM: General Matrix-Matrix Multiply
   ============================================================================ */

FBR_EXPORT void cblas_sgemm(char trans_a, char trans_b, int m, int n, int k,
                 float alpha, const float *a, int lda, const float *b, int ldb,
                 float beta, float *c, int ldc) {
    sgemm_ref(trans_a, trans_b, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_dgemm(char trans_a, char trans_b, int m, int n, int k,
                 double alpha, const double *a, int lda, const double *b, int ldb,
                 double beta, double *c, int ldc) {
    dgemm_ref(trans_a, trans_b, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_cgemm(char trans_a, char trans_b, int m, int n, int k,
                 float_complex alpha, const float_complex *a, int lda,
                 const float_complex *b, int ldb,
                 float_complex beta, float_complex *c, int ldc) {
    cgemm_ref(trans_a, trans_b, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_zgemm(char trans_a, char trans_b, int m, int n, int k,
                 double_complex alpha, const double_complex *a, int lda,
                 const double_complex *b, int ldb,
                 double_complex beta, double_complex *c, int ldc) {
    zgemm_ref(trans_a, trans_b, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* ============================================================================
   SYMM: Symmetric Matrix Multiply
   ============================================================================ */

FBR_EXPORT void cblas_ssymm(char side, char uplo, int m, int n,
                 float alpha, const float *a, int lda, const float *b, int ldb,
                 float beta, float *c, int ldc) {
    ssymm_ref(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_dsymm(char side, char uplo, int m, int n,
                 double alpha, const double *a, int lda, const double *b, int ldb,
                 double beta, double *c, int ldc) {
    dsymm_ref(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_csymm(char side, char uplo, int m, int n,
                 float_complex alpha, const float_complex *a, int lda,
                 const float_complex *b, int ldb,
                 float_complex beta, float_complex *c, int ldc) {
    csymm_ref(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_zsymm(char side, char uplo, int m, int n,
                 double_complex alpha, const double_complex *a, int lda,
                 const double_complex *b, int ldb,
                 double_complex beta, double_complex *c, int ldc) {
    zsymm_ref(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* ============================================================================
   HEMM: Hermitian Matrix Multiply (complex only)
   ============================================================================ */

FBR_EXPORT void cblas_chemm(char side, char uplo, int m, int n,
                 float_complex alpha, const float_complex *a, int lda,
                 const float_complex *b, int ldb,
                 float_complex beta, float_complex *c, int ldc) {
    chemm_ref(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_zhemm(char side, char uplo, int m, int n,
                 double_complex alpha, const double_complex *a, int lda,
                 const double_complex *b, int ldb,
                 double_complex beta, double_complex *c, int ldc) {
    zhemm_ref(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* ============================================================================
   SYRK: Symmetric Rank-k Update
   ============================================================================ */

FBR_EXPORT void cblas_ssyrk(char uplo, char trans, int n, int k,
                 float alpha, const float *a, int lda,
                 float beta, float *c, int ldc) {
    ssyrk_ref(uplo, trans, n, k, alpha, a, lda, beta, c, ldc);
}

FBR_EXPORT void cblas_dsyrk(char uplo, char trans, int n, int k,
                 double alpha, const double *a, int lda,
                 double beta, double *c, int ldc) {
    dsyrk_ref(uplo, trans, n, k, alpha, a, lda, beta, c, ldc);
}

FBR_EXPORT void cblas_csyrk(char uplo, char trans, int n, int k,
                 float_complex alpha, const float_complex *a, int lda,
                 float_complex beta, float_complex *c, int ldc) {
    csyrk_ref(uplo, trans, n, k, alpha, a, lda, beta, c, ldc);
}

FBR_EXPORT void cblas_zsyrk(char uplo, char trans, int n, int k,
                 double_complex alpha, const double_complex *a, int lda,
                 double_complex beta, double_complex *c, int ldc) {
    zsyrk_ref(uplo, trans, n, k, alpha, a, lda, beta, c, ldc);
}

/* ============================================================================
   HERK: Hermitian Rank-k Update (complex only; alpha/beta are real)
   ============================================================================ */

FBR_EXPORT void cblas_cherk(char uplo, char trans, int n, int k,
                 float alpha, const float_complex *a, int lda,
                 float beta, float_complex *c, int ldc) {
    cherk_ref(uplo, trans, n, k, alpha, a, lda, beta, c, ldc);
}

FBR_EXPORT void cblas_zherk(char uplo, char trans, int n, int k,
                 double alpha, const double_complex *a, int lda,
                 double beta, double_complex *c, int ldc) {
    zherk_ref(uplo, trans, n, k, alpha, a, lda, beta, c, ldc);
}

/* ============================================================================
   SYR2K: Symmetric Rank-2k Update
   ============================================================================ */

FBR_EXPORT void cblas_ssyr2k(char uplo, char trans, int n, int k,
                  float alpha, const float *a, int lda, const float *b, int ldb,
                  float beta, float *c, int ldc) {
    ssyr2k_ref(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_dsyr2k(char uplo, char trans, int n, int k,
                  double alpha, const double *a, int lda, const double *b, int ldb,
                  double beta, double *c, int ldc) {
    dsyr2k_ref(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_csyr2k(char uplo, char trans, int n, int k,
                  float_complex alpha, const float_complex *a, int lda,
                  const float_complex *b, int ldb,
                  float_complex beta, float_complex *c, int ldc) {
    csyr2k_ref(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_zsyr2k(char uplo, char trans, int n, int k,
                  double_complex alpha, const double_complex *a, int lda,
                  const double_complex *b, int ldb,
                  double_complex beta, double_complex *c, int ldc) {
    zsyr2k_ref(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* ============================================================================
   HER2K: Hermitian Rank-2k Update (complex only; beta is real)
   ============================================================================ */

FBR_EXPORT void cblas_cher2k(char uplo, char trans, int n, int k,
                  float_complex alpha, const float_complex *a, int lda,
                  const float_complex *b, int ldb,
                  float beta, float_complex *c, int ldc) {
    cher2k_ref(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void cblas_zher2k(char uplo, char trans, int n, int k,
                  double_complex alpha, const double_complex *a, int lda,
                  const double_complex *b, int ldb,
                  double beta, double_complex *c, int ldc) {
    zher2k_ref(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* ============================================================================
   TRMM: Triangular Matrix Multiply
   ============================================================================ */

FBR_EXPORT void cblas_strmm(char side, char uplo, char trans, char diag, int m, int n,
                 float alpha, const float *a, int lda,
                 float *b, int ldb) {
    strmm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

FBR_EXPORT void cblas_dtrmm(char side, char uplo, char trans, char diag, int m, int n,
                 double alpha, const double *a, int lda,
                 double *b, int ldb) {
    dtrmm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

FBR_EXPORT void cblas_ctrmm(char side, char uplo, char trans, char diag, int m, int n,
                 float_complex alpha, const float_complex *a, int lda,
                 float_complex *b, int ldb) {
    ctrmm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

FBR_EXPORT void cblas_ztrmm(char side, char uplo, char trans, char diag, int m, int n,
                 double_complex alpha, const double_complex *a, int lda,
                 double_complex *b, int ldb) {
    ztrmm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

/* ============================================================================
   TRSM: Triangular Matrix Solve
   ============================================================================ */

FBR_EXPORT void cblas_strsm(char side, char uplo, char trans, char diag, int m, int n,
                 float alpha, const float *a, int lda,
                 float *b, int ldb) {
    strsm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

FBR_EXPORT void cblas_dtrsm(char side, char uplo, char trans, char diag, int m, int n,
                 double alpha, const double *a, int lda,
                 double *b, int ldb) {
    dtrsm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

FBR_EXPORT void cblas_ctrsm(char side, char uplo, char trans, char diag, int m, int n,
                 float_complex alpha, const float_complex *a, int lda,
                 float_complex *b, int ldb) {
    ctrsm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}

FBR_EXPORT void cblas_ztrsm(char side, char uplo, char trans, char diag, int m, int n,
                 double_complex alpha, const double_complex *a, int lda,
                 double_complex *b, int ldb) {
    ztrsm_ref(side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb);
}
