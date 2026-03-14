/**
 * @file blas_l2_reference.h
 * @brief BLAS Level 2: Matrix-Vector Operations Reference Implementation
 *
 * Includes all reference implementations of BLAS Level 2 operations.
 * These are pure C23 implementations prioritizing correctness and clarity.
 *
 * BLAS Level 2 operations: 74 standard operations
 * - S prefix: Single precision (float)
 * - D prefix: Double precision (double)
 * - C prefix: Complex single precision (float _Complex)
 * - Z prefix: Complex double precision (double _Complex)
 *
 * Operations:
 * - GEMV: General matrix-vector multiply
 * - GBMV: General banded matrix-vector multiply
 * - HEMV/SYMV: Hermitian/Symmetric matrix-vector multiply
 * - HBMV/SBMV: Hermitian/Symmetric banded matrix-vector multiply
 * - HPMV/SPMV: Hermitian/Symmetric packed matrix-vector multiply
 * - TRMV: Triangular matrix-vector multiply
 * - TBMV: Triangular banded matrix-vector multiply
 * - TPMV: Triangular packed matrix-vector multiply
 * - TRSV: Triangular matrix-vector solve
 * - TBSV: Triangular banded matrix-vector solve
 * - TPSV: Triangular packed matrix-vector solve
 * - GER/GERU/GERC: General rank-1 update
 * - HER/HPMV: Hermitian rank-1 update
 * - HER2: Hermitian rank-2 update
 * - SYR/SPR: Symmetric rank-1 update
 * - SYR2/SPR2: Symmetric rank-2 update
 */

#ifndef BLAS_L2_REFERENCE_H
#define BLAS_L2_REFERENCE_H

#include "blas_attributes.h"
#include "blas_complex.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ====================================================================
   BLAS Level 2 - Single Precision (S prefix)
   ==================================================================== */

/* GEMV operations */
BLAS_L2_KERNEL void sgemv_ref(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx,
                              float beta, float *y, int incy);

/* GBMV operations */
BLAS_L2_KERNEL void sgbmv_ref(char trans, int m, int n, int kl, int ku, float alpha, const float *a, int lda,
                              const float *x, int incx, float beta, float *y, int incy);

/* HEMV/SYMV operations (symmetric for real) */
BLAS_L2_KERNEL void ssymv_ref(char uplo, int n, float alpha, const float *a, int lda, const float *x, int incx,
                              float beta, float *y, int incy);

/* SBMV operations */
BLAS_L2_KERNEL void ssbmv_ref(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x, int incx,
                              float beta, float *y, int incy);

/* SPMV operations */
BLAS_L2_KERNEL void sspmv_ref(char uplo, int n, float alpha, const float *ap, const float *x, int incx, float beta,
                              float *y, int incy);

/* TRMV operations */
BLAS_L2_KERNEL void strmv_ref(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx);

/* TBMV operations */
BLAS_L2_KERNEL void stbmv_ref(char uplo, char trans, char diag, int n, int k, const float *a, int lda, float *x,
                              int incx);

/* TPMV operations */
BLAS_L2_KERNEL void stpmv_ref(char uplo, char trans, char diag, int n, const float *ap, float *x, int incx);

/* TRSV operations */
BLAS_L2_KERNEL void strsv_ref(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx);

/* TBSV operations */
BLAS_L2_KERNEL void stbsv_ref(char uplo, char trans, char diag, int n, int k, const float *a, int lda, float *x,
                              int incx);

/* TPSV operations */
BLAS_L2_KERNEL void stpsv_ref(char uplo, char trans, char diag, int n, const float *ap, float *x, int incx);

/* GER operations */
BLAS_L2_KERNEL void sger_ref(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a,
                             int lda);

/* SYR operations */
BLAS_L2_KERNEL void ssyr_ref(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda);

/* SYR2 operations */
BLAS_L2_KERNEL void ssyr2_ref(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy,
                              float *a, int lda);

/* SPR operations */
BLAS_L2_KERNEL void sspr_ref(char uplo, int n, float alpha, const float *x, int incx, float *ap);

/* SPR2 operations */
BLAS_L2_KERNEL void sspr2_ref(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy,
                              float *ap);

/* ====================================================================
   BLAS Level 2 - Double Precision (D prefix)
   ==================================================================== */

/* GEMV operations */
BLAS_L2_KERNEL void dgemv_ref(char trans, int m, int n, double alpha, const double *a, int lda, const double *x,
                              int incx, double beta, double *y, int incy);

/* GBMV operations */
BLAS_L2_KERNEL void dgbmv_ref(char trans, int m, int n, int kl, int ku, double alpha, const double *a, int lda,
                              const double *x, int incx, double beta, double *y, int incy);

/* SYMV operations */
BLAS_L2_KERNEL void dsymv_ref(char uplo, int n, double alpha, const double *a, int lda, const double *x, int incx,
                              double beta, double *y, int incy);

/* SBMV operations */
BLAS_L2_KERNEL void dsbmv_ref(char uplo, int n, int k, double alpha, const double *a, int lda, const double *x,
                              int incx, double beta, double *y, int incy);

/* SPMV operations */
BLAS_L2_KERNEL void dspmv_ref(char uplo, int n, double alpha, const double *ap, const double *x, int incx, double beta,
                              double *y, int incy);

/* TRMV operations */
BLAS_L2_KERNEL void dtrmv_ref(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx);

/* TBMV operations */
BLAS_L2_KERNEL void dtbmv_ref(char uplo, char trans, char diag, int n, int k, const double *a, int lda, double *x,
                              int incx);

/* TPMV operations */
BLAS_L2_KERNEL void dtpmv_ref(char uplo, char trans, char diag, int n, const double *ap, double *x, int incx);

/* TRSV operations */
BLAS_L2_KERNEL void dtrsv_ref(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx);

/* TBSV operations */
BLAS_L2_KERNEL void dtbsv_ref(char uplo, char trans, char diag, int n, int k, const double *a, int lda, double *x,
                              int incx);

/* TPSV operations */
BLAS_L2_KERNEL void dtpsv_ref(char uplo, char trans, char diag, int n, const double *ap, double *x, int incx);

/* GER operations */
BLAS_L2_KERNEL void dger_ref(int m, int n, double alpha, const double *x, int incx, const double *y, int incy,
                             double *a, int lda);

/* SYR operations */
BLAS_L2_KERNEL void dsyr_ref(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda);

/* SYR2 operations */
BLAS_L2_KERNEL void dsyr2_ref(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy,
                              double *a, int lda);

/* SPR operations */
BLAS_L2_KERNEL void dspr_ref(char uplo, int n, double alpha, const double *x, int incx, double *ap);

/* SPR2 operations */
BLAS_L2_KERNEL void dspr2_ref(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy,
                              double *ap);

/* ====================================================================
   BLAS Level 2 - Complex Single Precision (C prefix)
   ==================================================================== */

/* GEMV operations */
BLAS_L2_KERNEL void cgemv_ref(char trans, int m, int n, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);

/* GBMV operations */
BLAS_L2_KERNEL void cgbmv_ref(char trans, int m, int n, int kl, int ku, float_complex alpha, const float_complex *a,
                              int lda, const float_complex *x, int incx, float_complex beta, float_complex *y,
                              int incy);

/* HEMV operations */
BLAS_L2_KERNEL void chemv_ref(char uplo, int n, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);

/* HBMV operations */
BLAS_L2_KERNEL void chbmv_ref(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);

/* HPMV operations */
BLAS_L2_KERNEL void chpmv_ref(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x,
                              int incx, float_complex beta, float_complex *y, int incy);

/* SBMV operations - Symmetric Banded (Complex) */
BLAS_L2_KERNEL void csbmv_ref(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);

/* TRMV operations */
BLAS_L2_KERNEL void ctrmv_ref(char uplo, char trans, char diag, int n, const float_complex *a, int lda,
                              float_complex *x, int incx);

/* TBMV operations */
BLAS_L2_KERNEL void ctbmv_ref(char uplo, char trans, char diag, int n, int k, const float_complex *a, int lda,
                              float_complex *x, int incx);

/* TPMV operations */
BLAS_L2_KERNEL void ctpmv_ref(char uplo, char trans, char diag, int n, const float_complex *ap, float_complex *x,
                              int incx);

/* TRSV operations */
BLAS_L2_KERNEL void ctrsv_ref(char uplo, char trans, char diag, int n, const float_complex *a, int lda,
                              float_complex *x, int incx);

/* TBSV operations */
BLAS_L2_KERNEL void ctbsv_ref(char uplo, char trans, char diag, int n, int k, const float_complex *a, int lda,
                              float_complex *x, int incx);

/* TPSV operations */
BLAS_L2_KERNEL void ctpsv_ref(char uplo, char trans, char diag, int n, const float_complex *ap, float_complex *x,
                              int incx);

/* GERU/GERC operations */
BLAS_L2_KERNEL void cgeru_ref(int m, int n, float_complex alpha, const float_complex *x, int incx,
                              const float_complex *y, int incy, float_complex *a, int lda);
BLAS_L2_KERNEL void cgerc_ref(int m, int n, float_complex alpha, const float_complex *x, int incx,
                              const float_complex *y, int incy, float_complex *a, int lda);

/* HER operations */
BLAS_L2_KERNEL void cher_ref(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *a,
                             int lda);

/* HER2 operations */
BLAS_L2_KERNEL void cher2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                              const float_complex *y, int incy, float_complex *a, int lda);

/* HPR operations */
BLAS_L2_KERNEL void chpr_ref(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *ap);

/* HPR2 operations */
BLAS_L2_KERNEL void chpr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                              const float_complex *y, int incy, float_complex *ap);

/* SYMV operations */
BLAS_L2_KERNEL void csymv_ref(char uplo, int n, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);

/* SYR operations */
BLAS_L2_KERNEL void csyr_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                             float_complex *a, int lda);

/* SYR2 operations */
BLAS_L2_KERNEL void csyr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                              const float_complex *y, int incy, float_complex *a, int lda);

/* SPMV operations */
BLAS_L2_KERNEL void cspmv_ref(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x,
                              int incx, float_complex beta, float_complex *y, int incy);

/* ====================================================================
   BLAS Level 2 - Complex Double Precision (Z prefix)
   ==================================================================== */

/* GEMV operations */
BLAS_L2_KERNEL void zgemv_ref(char trans, int m, int n, double_complex alpha, const double_complex *a, int lda,
                              const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* GBMV operations */
BLAS_L2_KERNEL void zgbmv_ref(char trans, int m, int n, int kl, int ku, double_complex alpha, const double_complex *a,
                              int lda, const double_complex *x, int incx, double_complex beta, double_complex *y,
                              int incy);

/* HEMV operations */
BLAS_L2_KERNEL void zhemv_ref(char uplo, int n, double_complex alpha, const double_complex *a, int lda,
                              const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* HBMV operations */
BLAS_L2_KERNEL void zhbmv_ref(char uplo, int n, int k, double_complex alpha, const double_complex *a, int lda,
                              const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* HPMV operations */
BLAS_L2_KERNEL void zhpmv_ref(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x,
                              int incx, double_complex beta, double_complex *y, int incy);

/* SBMV operations - Symmetric Banded (Complex) */
BLAS_L2_KERNEL void zsbmv_ref(char uplo, int n, int k, double_complex alpha, const double_complex *a, int lda,
                              const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* TRMV operations */
BLAS_L2_KERNEL void ztrmv_ref(char uplo, char trans, char diag, int n, const double_complex *a, int lda,
                              double_complex *x, int incx);

/* TBMV operations */
BLAS_L2_KERNEL void ztbmv_ref(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda,
                              double_complex *x, int incx);

/* TPMV operations */
BLAS_L2_KERNEL void ztpmv_ref(char uplo, char trans, char diag, int n, const double_complex *ap, double_complex *x,
                              int incx);

/* TRSV operations */
BLAS_L2_KERNEL void ztrsv_ref(char uplo, char trans, char diag, int n, const double_complex *a, int lda,
                              double_complex *x, int incx);

/* TBSV operations */
BLAS_L2_KERNEL void ztbsv_ref(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda,
                              double_complex *x, int incx);

/* TPSV operations */
BLAS_L2_KERNEL void ztpsv_ref(char uplo, char trans, char diag, int n, const double_complex *ap, double_complex *x,
                              int incx);

/* GERU/GERC operations */
BLAS_L2_KERNEL void zgeru_ref(int m, int n, double_complex alpha, const double_complex *x, int incx,
                              const double_complex *y, int incy, double_complex *a, int lda);
BLAS_L2_KERNEL void zgerc_ref(int m, int n, double_complex alpha, const double_complex *x, int incx,
                              const double_complex *y, int incy, double_complex *a, int lda);

/* HER operations */
BLAS_L2_KERNEL void zher_ref(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *a,
                             int lda);

/* HER2 operations */
BLAS_L2_KERNEL void zher2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                              const double_complex *y, int incy, double_complex *a, int lda);

/* HPR operations */
BLAS_L2_KERNEL void zhpr_ref(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *ap);

/* HPR2 operations */
BLAS_L2_KERNEL void zhpr2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                              const double_complex *y, int incy, double_complex *ap);

/* SYMV operations */
BLAS_L2_KERNEL void zsymv_ref(char uplo, int n, double_complex alpha, const double_complex *a, int lda,
                              const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* SYR operations */
BLAS_L2_KERNEL void zsyr_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                             double_complex *a, int lda);

/* SYR2 operations */
BLAS_L2_KERNEL void zsyr2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                              const double_complex *y, int incy, double_complex *a, int lda);

/* SPMV operations */
BLAS_L2_KERNEL void zspmv_ref(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x,
                              int incx, double_complex beta, double_complex *y, int incy);

/* ====================================================================
   Standard CBLAS Wrappers for BLAS Level 2
   (int Order as first param; int enums for trans/uplo/diag/side)
   ==================================================================== */

/* GEMV: General Matrix-Vector Multiply */
FBR_EXPORT void cblas_sgemv(int Order, int Trans, int M, int N, float alpha, const float *A, int lda, const float *x,
                            int incX, float beta, float *y, int incY);
FBR_EXPORT void cblas_dgemv(int Order, int Trans, int M, int N, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY);
FBR_EXPORT void cblas_cgemv(int Order, int Trans, int M, int N, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zgemv(int Order, int Trans, int M, int N, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* GBMV: General Banded Matrix-Vector Multiply */
FBR_EXPORT void cblas_sgbmv(int Order, int Trans, int M, int N, int KL, int KU, float alpha, const float *A, int lda,
                            const float *x, int incX, float beta, float *y, int incY);
FBR_EXPORT void cblas_dgbmv(int Order, int Trans, int M, int N, int KL, int KU, double alpha, const double *A, int lda,
                            const double *x, int incX, double beta, double *y, int incY);
FBR_EXPORT void cblas_cgbmv(int Order, int Trans, int M, int N, int KL, int KU, float_complex alpha,
                            const float_complex *A, int lda, const float_complex *x, int incX, float_complex beta,
                            float_complex *y, int incY);
FBR_EXPORT void cblas_zgbmv(int Order, int Trans, int M, int N, int KL, int KU, double_complex alpha,
                            const double_complex *A, int lda, const double_complex *x, int incX, double_complex beta,
                            double_complex *y, int incY);

/* SYMV/HEMV: Symmetric/Hermitian Matrix-Vector Multiply */
FBR_EXPORT void cblas_ssymv(int Order, int Uplo, int N, float alpha, const float *A, int lda, const float *x, int incX,
                            float beta, float *y, int incY);
FBR_EXPORT void cblas_dsymv(int Order, int Uplo, int N, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY);
FBR_EXPORT void cblas_chemv(int Order, int Uplo, int N, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zhemv(int Order, int Uplo, int N, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* GER: General Rank-1 Update */
FBR_EXPORT void cblas_sger(int Order, int M, int N, float alpha, const float *x, int incX, const float *y, int incY,
                           float *A, int lda);
FBR_EXPORT void cblas_dger(int Order, int M, int N, double alpha, const double *x, int incX, const double *y, int incY,
                           double *A, int lda);
FBR_EXPORT void cblas_cgeru(int Order, int M, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda);
FBR_EXPORT void cblas_cgerc(int Order, int M, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda);
FBR_EXPORT void cblas_zgeru(int Order, int M, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda);
FBR_EXPORT void cblas_zgerc(int Order, int M, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda);

/* SYR/HER: Symmetric/Hermitian Rank-1 Update */
FBR_EXPORT void cblas_ssyr(int Order, int Uplo, int N, float alpha, const float *x, int incX, float *A, int lda);
FBR_EXPORT void cblas_dsyr(int Order, int Uplo, int N, double alpha, const double *x, int incX, double *A, int lda);
FBR_EXPORT void cblas_cher(int Order, int Uplo, int N, float alpha, const float_complex *x, int incX, float_complex *A,
                           int lda);
FBR_EXPORT void cblas_zher(int Order, int Uplo, int N, double alpha, const double_complex *x, int incX,
                           double_complex *A, int lda);

/* SYR2/HER2: Symmetric/Hermitian Rank-2 Update */
FBR_EXPORT void cblas_ssyr2(int Order, int Uplo, int N, float alpha, const float *x, int incX, const float *y, int incY,
                            float *A, int lda);
FBR_EXPORT void cblas_dsyr2(int Order, int Uplo, int N, double alpha, const double *x, int incX, const double *y,
                            int incY, double *A, int lda);
FBR_EXPORT void cblas_cher2(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda);
FBR_EXPORT void cblas_zher2(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda);

/* SPR/HPR: Symmetric/Hermitian Packed Rank-1 Update */
FBR_EXPORT void cblas_sspr(int Order, int Uplo, int N, float alpha, const float *x, int incX, float *AP);
FBR_EXPORT void cblas_dspr(int Order, int Uplo, int N, double alpha, const double *x, int incX, double *AP);
FBR_EXPORT void cblas_chpr(int Order, int Uplo, int N, float alpha, const float_complex *x, int incX,
                           float_complex *AP);
FBR_EXPORT void cblas_zhpr(int Order, int Uplo, int N, double alpha, const double_complex *x, int incX,
                           double_complex *AP);

/* SPR2/HPR2: Symmetric/Hermitian Packed Rank-2 Update */
FBR_EXPORT void cblas_sspr2(int Order, int Uplo, int N, float alpha, const float *x, int incX, const float *y, int incY,
                            float *AP);
FBR_EXPORT void cblas_dspr2(int Order, int Uplo, int N, double alpha, const double *x, int incX, const double *y,
                            int incY, double *AP);
FBR_EXPORT void cblas_chpr2(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *AP);
FBR_EXPORT void cblas_zhpr2(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *AP);

/* TRMV: Triangular Matrix-Vector Multiply */
FBR_EXPORT void cblas_strmv(int Order, int Uplo, int TransA, int Diag, int N, const float *A, int lda, float *x,
                            int incX);
FBR_EXPORT void cblas_dtrmv(int Order, int Uplo, int TransA, int Diag, int N, const double *A, int lda, double *x,
                            int incX);
FBR_EXPORT void cblas_ctrmv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *A, int lda,
                            float_complex *x, int incX);
FBR_EXPORT void cblas_ztrmv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *A, int lda,
                            double_complex *x, int incX);

/* TRSV: Triangular Matrix-Vector Solve */
FBR_EXPORT void cblas_strsv(int Order, int Uplo, int TransA, int Diag, int N, const float *A, int lda, float *x,
                            int incX);
FBR_EXPORT void cblas_dtrsv(int Order, int Uplo, int TransA, int Diag, int N, const double *A, int lda, double *x,
                            int incX);
FBR_EXPORT void cblas_ctrsv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *A, int lda,
                            float_complex *x, int incX);
FBR_EXPORT void cblas_ztrsv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *A, int lda,
                            double_complex *x, int incX);

/* CSYMV/ZSYMV: Complex Symmetric Matrix-Vector Multiply */
FBR_EXPORT void cblas_csymv(int Order, int Uplo, int N, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zsymv(int Order, int Uplo, int N, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* CSYR/ZSYR: Complex Symmetric Rank-1 Update */
FBR_EXPORT void cblas_csyr(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                           float_complex *A, int lda);
FBR_EXPORT void cblas_zsyr(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                           double_complex *A, int lda);

/* CSYR2/ZSYR2: Complex Symmetric Rank-2 Update */
FBR_EXPORT void cblas_csyr2(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda);
FBR_EXPORT void cblas_zsyr2(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda);

/* CSPMV/ZSPMV: Complex Symmetric Packed Matrix-Vector Multiply */
FBR_EXPORT void cblas_cspmv(int Order, int Uplo, int N, float_complex alpha, const float_complex *AP,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zspmv(int Order, int Uplo, int N, double_complex alpha, const double_complex *AP,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* SSBMV/DSBMV: Symmetric Banded Matrix-Vector Multiply */
FBR_EXPORT void cblas_ssbmv(int Order, int Uplo, int N, int K, float alpha, const float *A, int lda, const float *x,
                            int incX, float beta, float *y, int incY);
FBR_EXPORT void cblas_dsbmv(int Order, int Uplo, int N, int K, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY);

/* CHBMV/ZHBMV: Hermitian Banded Matrix-Vector Multiply */
FBR_EXPORT void cblas_chbmv(int Order, int Uplo, int N, int K, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zhbmv(int Order, int Uplo, int N, int K, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* CSBMV/ZSBMV: Complex Symmetric Banded */
FBR_EXPORT void cblas_csbmv(int Order, int Uplo, int N, int K, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zsbmv(int Order, int Uplo, int N, int K, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* SSPMV/DSPMV: Symmetric Packed Matrix-Vector Multiply */
FBR_EXPORT void cblas_sspmv(int Order, int Uplo, int N, float alpha, const float *AP, const float *x, int incX,
                            float beta, float *y, int incY);
FBR_EXPORT void cblas_dspmv(int Order, int Uplo, int N, double alpha, const double *AP, const double *x, int incX,
                            double beta, double *y, int incY);

/* CHPMV/ZHPMV: Hermitian Packed Matrix-Vector Multiply */
FBR_EXPORT void cblas_chpmv(int Order, int Uplo, int N, float_complex alpha, const float_complex *AP,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY);
FBR_EXPORT void cblas_zhpmv(int Order, int Uplo, int N, double_complex alpha, const double_complex *AP,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY);

/* STBMV/DTBMV/CTBMV/ZTBMV: Triangular Banded Matrix-Vector Multiply */
FBR_EXPORT void cblas_stbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float *A, int lda, float *x,
                            int incX);
FBR_EXPORT void cblas_dtbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double *A, int lda,
                            double *x, int incX);
FBR_EXPORT void cblas_ctbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float_complex *A, int lda,
                            float_complex *x, int incX);
FBR_EXPORT void cblas_ztbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double_complex *A, int lda,
                            double_complex *x, int incX);

/* STPMV/DTPMV/CTPMV/ZTPMV: Triangular Packed Matrix-Vector Multiply */
FBR_EXPORT void cblas_stpmv(int Order, int Uplo, int TransA, int Diag, int N, const float *AP, float *x, int incX);
FBR_EXPORT void cblas_dtpmv(int Order, int Uplo, int TransA, int Diag, int N, const double *AP, double *x, int incX);
FBR_EXPORT void cblas_ctpmv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *AP, float_complex *x,
                            int incX);
FBR_EXPORT void cblas_ztpmv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *AP,
                            double_complex *x, int incX);

/* STBSV/DTBSV/CTBSV/ZTBSV: Triangular Banded Matrix-Vector Solve */
FBR_EXPORT void cblas_stbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float *A, int lda, float *x,
                            int incX);
FBR_EXPORT void cblas_dtbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double *A, int lda,
                            double *x, int incX);
FBR_EXPORT void cblas_ctbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float_complex *A, int lda,
                            float_complex *x, int incX);
FBR_EXPORT void cblas_ztbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double_complex *A, int lda,
                            double_complex *x, int incX);

/* STPSV/DTPSV/CTPSV/ZTPSV: Triangular Packed Matrix-Vector Solve */
FBR_EXPORT void cblas_stpsv(int Order, int Uplo, int TransA, int Diag, int N, const float *AP, float *x, int incX);
FBR_EXPORT void cblas_dtpsv(int Order, int Uplo, int TransA, int Diag, int N, const double *AP, double *x, int incX);
FBR_EXPORT void cblas_ctpsv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *AP, float_complex *x,
                            int incX);
FBR_EXPORT void cblas_ztpsv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *AP,
                            double_complex *x, int incX);

/* SHBMV/DHBMV: Real aliases (same as SBMV) */
FBR_EXPORT void cblas_shbmv(int Order, int Uplo, int N, int K, float alpha, const float *A, int lda, const float *x,
                            int incX, float beta, float *y, int incY);
FBR_EXPORT void cblas_dhbmv(int Order, int Uplo, int N, int K, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY);

/* SHPMV/DHPMV: Real aliases (same as SPMV) */
FBR_EXPORT void cblas_shpmv(int Order, int Uplo, int N, float alpha, const float *AP, const float *x, int incX,
                            float beta, float *y, int incY);
FBR_EXPORT void cblas_dhpmv(int Order, int Uplo, int N, double alpha, const double *AP, const double *x, int incX,
                            double beta, double *y, int incY);

#ifdef __cplusplus
}
#endif

#endif /* BLAS_L2_REFERENCE_H */

