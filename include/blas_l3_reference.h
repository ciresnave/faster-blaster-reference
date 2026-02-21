/**
 * @file blas_l3_reference.h
 * @brief BLAS Level 3: Matrix-Matrix Operations Reference Implementation
 *
 * Includes all reference implementations of BLAS Level 3 operations.
 * These are pure C23 implementations prioritizing correctness and clarity.
 *
 * BLAS Level 3 operations: 27 standard operations
 * - S prefix: Single precision (float)
 * - D prefix: Double precision (double)
 * - C prefix: Complex single precision (float _Complex)
 * - Z prefix: Complex double precision (double _Complex)
 *
 * Operations:
 * - GEMM: General matrix-matrix multiply
 * - HEMM/SYMM: Hermitian/Symmetric matrix multiply
 * - HERK/SYRK: Hermitian/Symmetric rank-k update
 * - HER2K/SYR2K: Hermitian/Symmetric rank-2k update
 * - TRMM: Triangular matrix multiply
 * - TRSM: Triangular matrix solve
 *
 * Performance Note:
 * These are reference implementations - correctness first, not optimized.
 * Typical performance: 0.01x - 0.1x of optimized implementations.
 * Use these for validation and correctness testing only.
 */

#ifndef BLAS_L3_REFERENCE_H
#define BLAS_L3_REFERENCE_H

#include "blas_attributes.h"
#include "blas_complex.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   BLAS Level 3 - Single Precision (S prefix)
   ==================================================================== */

/* GEMM operations */
BLAS_L3_KERNEL void sgemm_ref(char trans_a, char trans_b, int m, int n, int k, float alpha, const float *a, int lda,
                              const float *b, int ldb, float beta, float *c, int ldc);

/* SYMM operations */
BLAS_L3_KERNEL void ssymm_ref(char side, char uplo, int m, int n, float alpha, const float *a, int lda, const float *b,
                              int ldb, float beta, float *c, int ldc);

/* SYRK operations */
BLAS_L3_KERNEL void ssyrk_ref(char uplo, char trans, int n, int k, float alpha, const float *a, int lda, float beta,
                              float *c, int ldc);

/* SYR2K operations */
BLAS_L3_KERNEL void ssyr2k_ref(char uplo, char trans, int n, int k, float alpha, const float *a, int lda,
                               const float *b, int ldb, float beta, float *c, int ldc);

/* TRMM operations */
BLAS_L3_KERNEL void strmm_ref(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a,
                              int lda, float *b, int ldb);

/* TRSM operations */
BLAS_L3_KERNEL void strsm_ref(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a,
                              int lda, float *b, int ldb);

/* ====================================================================
   BLAS Level 3 - Double Precision (D prefix)
   ==================================================================== */

/* GEMM operations */
BLAS_L3_KERNEL void dgemm_ref(char trans_a, char trans_b, int m, int n, int k, double alpha, const double *a, int lda,
                              const double *b, int ldb, double beta, double *c, int ldc);

/* SYMM operations */
BLAS_L3_KERNEL void dsymm_ref(char side, char uplo, int m, int n, double alpha, const double *a, int lda,
                              const double *b, int ldb, double beta, double *c, int ldc);

/* SYRK operations */
BLAS_L3_KERNEL void dsyrk_ref(char uplo, char trans, int n, int k, double alpha, const double *a, int lda, double beta,
                              double *c, int ldc);

/* SYR2K operations */
BLAS_L3_KERNEL void dsyr2k_ref(char uplo, char trans, int n, int k, double alpha, const double *a, int lda,
                               const double *b, int ldb, double beta, double *c, int ldc);

/* TRMM operations */
BLAS_L3_KERNEL void dtrmm_ref(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double *a,
                              int lda, double *b, int ldb);

/* TRSM operations */
BLAS_L3_KERNEL void dtrsm_ref(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double *a,
                              int lda, double *b, int ldb);

/* ====================================================================
   BLAS Level 3 - Complex Single Precision (C prefix)
   ==================================================================== */

/* GEMM operations */
BLAS_L3_KERNEL void cgemm_ref(char trans_a, char trans_b, int m, int n, int k, float_complex alpha,
                              const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta,
                              float_complex *c, int ldc);

/* HEMM operations */
BLAS_L3_KERNEL void chemm_ref(char side, char uplo, int m, int n, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);

/* HERK operations */
BLAS_L3_KERNEL void cherk_ref(char uplo, char trans, int n, int k, float alpha, const float_complex *a, int lda,
                              float beta, float_complex *c, int ldc);

/* HER2K operations */
BLAS_L3_KERNEL void cher2k_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a,
                               int lda, const float_complex *b, int ldb, float beta, float_complex *c, int ldc);

/* SYMM operations */
BLAS_L3_KERNEL void csymm_ref(char side, char uplo, int m, int n, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);

/* SYRK operations */
BLAS_L3_KERNEL void csyrk_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a, int lda,
                              float_complex beta, float_complex *c, int ldc);

/* SYR2K operations */
BLAS_L3_KERNEL void csyr2k_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a,
                               int lda, const float_complex *b, int ldb, float_complex beta, float_complex *c, int ldc);

/* TRMM operations */
BLAS_L3_KERNEL void ctrmm_ref(char side, char uplo, char trans, char diag, int m, int n, float_complex alpha,
                              const float_complex *a, int lda, float_complex *b, int ldb);

/* TRSM operations */
BLAS_L3_KERNEL void ctrsm_ref(char side, char uplo, char trans, char diag, int m, int n, float_complex alpha,
                              const float_complex *a, int lda, float_complex *b, int ldb);

/* ====================================================================
   BLAS Level 3 - Complex Double Precision (Z prefix)
   ==================================================================== */

/* GEMM operations */
BLAS_L3_KERNEL void zgemm_ref(char trans_a, char trans_b, int m, int n, int k, double_complex alpha,
                              const double_complex *a, int lda, const double_complex *b, int ldb, double_complex beta,
                              double_complex *c, int ldc);

/* HEMM operations */
BLAS_L3_KERNEL void zhemm_ref(char side, char uplo, int m, int n, double_complex alpha, const double_complex *a,
                              int lda, const double_complex *b, int ldb, double_complex beta, double_complex *c,
                              int ldc);

/* HERK operations */
BLAS_L3_KERNEL void zherk_ref(char uplo, char trans, int n, int k, double alpha, const double_complex *a, int lda,
                              double beta, double_complex *c, int ldc);

/* HER2K operations */
BLAS_L3_KERNEL void zher2k_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                               int lda, const double_complex *b, int ldb, double beta, double_complex *c, int ldc);

/* SYMM operations */
BLAS_L3_KERNEL void zsymm_ref(char side, char uplo, int m, int n, double_complex alpha, const double_complex *a,
                              int lda, const double_complex *b, int ldb, double_complex beta, double_complex *c,
                              int ldc);

/* SYRK operations */
BLAS_L3_KERNEL void zsyrk_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                              int lda, double_complex beta, double_complex *c, int ldc);

/* SYR2K operations */
BLAS_L3_KERNEL void zsyr2k_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                               int lda, const double_complex *b, int ldb, double_complex beta, double_complex *c,
                               int ldc);

/* TRMM operations */
BLAS_L3_KERNEL void ztrmm_ref(char side, char uplo, char trans, char diag, int m, int n, double_complex alpha,
                              const double_complex *a, int lda, double_complex *b, int ldb);

/* TRSM operations */
BLAS_L3_KERNEL void ztrsm_ref(char side, char uplo, char trans, char diag, int m, int n, double_complex alpha,
                              const double_complex *a, int lda, double_complex *b, int ldb);

#ifdef __cplusplus
}
#endif

#endif /* BLAS_L3_REFERENCE_H */

