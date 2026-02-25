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
   CBLAS C99-Compatible Wrappers for BLAS Level 2
   ==================================================================== */

/* GEMV: General Matrix-Vector Multiply */
void cblas_sgemv(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy);
void cblas_dgemv(char trans, int m, int n, double alpha, const double *a, int lda, const double *x, int incx,
                 double beta, double *y, int incy);
void cblas_cgemv(char trans, int m, int n, float_complex alpha, const float_complex *a, int lda,
                 const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);
void cblas_zgemv(char trans, int m, int n, double_complex alpha, const double_complex *a, int lda,
                 const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* GBMV: General Banded Matrix-Vector Multiply */
void cblas_sgbmv(char trans, int m, int n, int kl, int ku, float alpha, const float *a, int lda, const float *x,
                 int incx, float beta, float *y, int incy);
void cblas_dgbmv(char trans, int m, int n, int kl, int ku, double alpha, const double *a, int lda, const double *x,
                 int incx, double beta, double *y, int incy);
void cblas_cgbmv(char trans, int m, int n, int kl, int ku, float_complex alpha, const float_complex *a, int lda,
                 const float_complex *x, int incx, float_complex beta, float_complex *y, int incy);
void cblas_zgbmv(char trans, int m, int n, int kl, int ku, double_complex alpha, const double_complex *a, int lda,
                 const double_complex *x, int incx, double_complex beta, double_complex *y, int incy);

/* SYMV/HEMV: Symmetric/Hermitian Matrix-Vector Multiply */
void cblas_ssymv(char uplo, int n, float alpha, const float *a, int lda, const float *x, int incx, float beta,
                 float *y, int incy);
void cblas_dsymv(char uplo, int n, double alpha, const double *a, int lda, const double *x, int incx, double beta,
                 double *y, int incy);
void cblas_chemv(char uplo, int n, float_complex alpha, const float_complex *a, int lda, const float_complex *x,
                 int incx, float_complex beta, float_complex *y, int incy);
void cblas_zhemv(char uplo, int n, double_complex alpha, const double_complex *a, int lda, const double_complex *x,
                 int incx, double_complex beta, double_complex *y, int incy);

/* GER: General Rank-1 Update */
void cblas_sger(int m, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda);
void cblas_dger(int m, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a, int lda);
void cblas_cgeru(int m, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda);
void cblas_cgerc(int m, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda);
void cblas_zgeru(int m, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda);
void cblas_zgerc(int m, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda);

/* SYR/HER: Symmetric/Hermitian Rank-1 Update */
void cblas_ssyr(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda);
void cblas_dsyr(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda);
void cblas_cher(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *a, int lda);
void cblas_zher(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *a, int lda);

/* TRMV: Triangular Matrix-Vector Multiply */
void cblas_strmv(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx);
void cblas_dtrmv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx);
void cblas_ctrmv(char uplo, char trans, char diag, int n, const float_complex *a, int lda, float_complex *x,
                 int incx);
void cblas_ztrmv(char uplo, char trans, char diag, int n, const double_complex *a, int lda, double_complex *x,
                 int incx);

/* TRSV: Triangular Matrix-Vector Solve */
void cblas_strsv(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx);
void cblas_dtrsv(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx);
void cblas_ctrsv(char uplo, char trans, char diag, int n, const float_complex *a, int lda, float_complex *x,
                 int incx);
void cblas_ztrsv(char uplo, char trans, char diag, int n, const double_complex *a, int lda, double_complex *x,
                 int incx);

/* CSYMV/ZSYMV: Complex Symmetric Matrix-Vector Multiply (C/Z precisions only) */
void cblas_csymv(char uplo, int n, float_complex alpha, const float_complex *a, int lda, const float_complex *x,
                 int incx, float_complex beta, float_complex *y, int incy);
void cblas_zsymv(char uplo, int n, double_complex alpha, const double_complex *a, int lda, const double_complex *x,
                 int incx, double_complex beta, double_complex *y, int incy);

/* CSYR/ZSYR: Complex Symmetric Rank-1 Update (C/Z precisions only) */
void cblas_csyr(char uplo, int n, float_complex alpha, const float_complex *x, int incx, float_complex *a, int lda);
void cblas_zsyr(char uplo, int n, double_complex alpha, const double_complex *x, int incx, double_complex *a, int lda);

/* CSYR2/ZSYR2: Complex Symmetric Rank-2 Update (C/Z precisions only) */
void cblas_csyr2(char uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                 int incy, float_complex *a, int lda);
void cblas_zsyr2(char uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
                 int incy, double_complex *a, int lda);

/* CSPMV/ZSPMV: Complex Symmetric Packed Matrix-Vector Multiply (C/Z precisions only) */
void cblas_cspmv(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x, int incx,
                 float_complex beta, float_complex *y, int incy);
void cblas_zspmv(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x, int incx,
                 double_complex beta, double_complex *y, int incy);

/* Fortran ABI wrappers for operations with updated implementations */

/* TBSV Fortran ABI: solve triangular banded system op(A)*x = b */
void stbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const float *a, const int *lda,
            float *x, const int *incx);
void dtbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const double *a, const int *lda,
            double *x, const int *incx);

/* HBMV Fortran ABI: symmetric/Hermitian banded matrix-vector multiply (real) */
void shbmv_(const char *uplo, const int *n, const int *k, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy);
void dhbmv_(const char *uplo, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy);

#ifdef __cplusplus
}
#endif

#endif /* BLAS_L2_REFERENCE_H */

