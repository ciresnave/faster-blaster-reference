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

/* ====================================================================
   Standard CBLAS Level 3 Wrappers (int Order first; int enums for Trans/Uplo/etc.)
   ==================================================================== */

/* GEMM */
FBR_EXPORT void cblas_sgemm(int Order, int TransA, int TransB, int M, int N, int K, float alpha, const float *A,
                            int lda, const float *B, int ldb, float beta, float *C, int ldc);
FBR_EXPORT void cblas_dgemm(int Order, int TransA, int TransB, int M, int N, int K, double alpha, const double *A,
                            int lda, const double *B, int ldb, double beta, double *C, int ldc);
FBR_EXPORT void cblas_cgemm(int Order, int TransA, int TransB, int M, int N, int K, float_complex alpha,
                            const float_complex *A, int lda, const float_complex *B, int ldb, float_complex beta,
                            float_complex *C, int ldc);
FBR_EXPORT void cblas_zgemm(int Order, int TransA, int TransB, int M, int N, int K, double_complex alpha,
                            const double_complex *A, int lda, const double_complex *B, int ldb, double_complex beta,
                            double_complex *C, int ldc);

/* SYMM */
FBR_EXPORT void cblas_ssymm(int Order, int Side, int Uplo, int M, int N, float alpha, const float *A, int lda,
                            const float *B, int ldb, float beta, float *C, int ldc);
FBR_EXPORT void cblas_dsymm(int Order, int Side, int Uplo, int M, int N, double alpha, const double *A, int lda,
                            const double *B, int ldb, double beta, double *C, int ldc);
FBR_EXPORT void cblas_csymm(int Order, int Side, int Uplo, int M, int N, float_complex alpha, const float_complex *A,
                            int lda, const float_complex *B, int ldb, float_complex beta, float_complex *C, int ldc);
FBR_EXPORT void cblas_zsymm(int Order, int Side, int Uplo, int M, int N, double_complex alpha, const double_complex *A,
                            int lda, const double_complex *B, int ldb, double_complex beta, double_complex *C, int ldc);

/* HEMM (complex only) */
FBR_EXPORT void cblas_chemm(int Order, int Side, int Uplo, int M, int N, float_complex alpha, const float_complex *A,
                            int lda, const float_complex *B, int ldb, float_complex beta, float_complex *C, int ldc);
FBR_EXPORT void cblas_zhemm(int Order, int Side, int Uplo, int M, int N, double_complex alpha, const double_complex *A,
                            int lda, const double_complex *B, int ldb, double_complex beta, double_complex *C, int ldc);

/* SYRK */
FBR_EXPORT void cblas_ssyrk(int Order, int Uplo, int Trans, int N, int K, float alpha, const float *A, int lda,
                            float beta, float *C, int ldc);
FBR_EXPORT void cblas_dsyrk(int Order, int Uplo, int Trans, int N, int K, double alpha, const double *A, int lda,
                            double beta, double *C, int ldc);
FBR_EXPORT void cblas_csyrk(int Order, int Uplo, int Trans, int N, int K, float_complex alpha, const float_complex *A,
                            int lda, float_complex beta, float_complex *C, int ldc);
FBR_EXPORT void cblas_zsyrk(int Order, int Uplo, int Trans, int N, int K, double_complex alpha, const double_complex *A,
                            int lda, double_complex beta, double_complex *C, int ldc);

/* HERK (complex only; alpha/beta are real) */
FBR_EXPORT void cblas_cherk(int Order, int Uplo, int Trans, int N, int K, float alpha, const float_complex *A, int lda,
                            float beta, float_complex *C, int ldc);
FBR_EXPORT void cblas_zherk(int Order, int Uplo, int Trans, int N, int K, double alpha, const double_complex *A,
                            int lda, double beta, double_complex *C, int ldc);

/* SYR2K */
FBR_EXPORT void cblas_ssyr2k(int Order, int Uplo, int Trans, int N, int K, float alpha, const float *A, int lda,
                             const float *B, int ldb, float beta, float *C, int ldc);
FBR_EXPORT void cblas_dsyr2k(int Order, int Uplo, int Trans, int N, int K, double alpha, const double *A, int lda,
                             const double *B, int ldb, double beta, double *C, int ldc);
FBR_EXPORT void cblas_csyr2k(int Order, int Uplo, int Trans, int N, int K, float_complex alpha, const float_complex *A,
                             int lda, const float_complex *B, int ldb, float_complex beta, float_complex *C, int ldc);
FBR_EXPORT void cblas_zsyr2k(int Order, int Uplo, int Trans, int N, int K, double_complex alpha,
                             const double_complex *A, int lda, const double_complex *B, int ldb, double_complex beta,
                             double_complex *C, int ldc);

/* HER2K (complex only; beta is real) */
FBR_EXPORT void cblas_cher2k(int Order, int Uplo, int Trans, int N, int K, float_complex alpha, const float_complex *A,
                             int lda, const float_complex *B, int ldb, float beta, float_complex *C, int ldc);
FBR_EXPORT void cblas_zher2k(int Order, int Uplo, int Trans, int N, int K, double_complex alpha,
                             const double_complex *A, int lda, const double_complex *B, int ldb, double beta,
                             double_complex *C, int ldc);

/* TRMM */
FBR_EXPORT void cblas_strmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float alpha,
                            const float *A, int lda, float *B, int ldb);
FBR_EXPORT void cblas_dtrmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double alpha,
                            const double *A, int lda, double *B, int ldb);
FBR_EXPORT void cblas_ctrmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float_complex alpha,
                            const float_complex *A, int lda, float_complex *B, int ldb);
FBR_EXPORT void cblas_ztrmm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double_complex alpha,
                            const double_complex *A, int lda, double_complex *B, int ldb);

/* TRSM */
FBR_EXPORT void cblas_strsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float alpha,
                            const float *A, int lda, float *B, int ldb);
FBR_EXPORT void cblas_dtrsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double alpha,
                            const double *A, int lda, double *B, int ldb);
FBR_EXPORT void cblas_ctrsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, float_complex alpha,
                            const float_complex *A, int lda, float_complex *B, int ldb);
FBR_EXPORT void cblas_ztrsm(int Order, int Side, int Uplo, int TransA, int Diag, int M, int N, double_complex alpha,
                            const double_complex *A, int lda, double_complex *B, int ldb);

/* GEMMT - triangular result matrix-matrix multiply */
BLAS_L3_KERNEL void sgemmt_ref(char uplo, char transa, char transb, int n, int k,
                               float alpha, const float *a, int lda, const float *b, int ldb,
                               float beta, float *c, int ldc);
BLAS_L3_KERNEL void dgemmt_ref(char uplo, char transa, char transb, int n, int k,
                               double alpha, const double *a, int lda, const double *b, int ldb,
                               double beta, double *c, int ldc);
BLAS_L3_KERNEL void cgemmt_ref(char uplo, char transa, char transb, int n, int k,
                               float_complex alpha, const float_complex *a, int lda,
                               const float_complex *b, int ldb,
                               float_complex beta, float_complex *c, int ldc);
BLAS_L3_KERNEL void zgemmt_ref(char uplo, char transa, char transb, int n, int k,
                               double_complex alpha, const double_complex *a, int lda,
                               const double_complex *b, int ldb,
                               double_complex beta, double_complex *c, int ldc);

void sgemmt(char uplo, char transa, char transb, int n, int k,
            float alpha, const float *a, int lda, const float *b, int ldb,
            float beta, float *c, int ldc);
void dgemmt(char uplo, char transa, char transb, int n, int k,
            double alpha, const double *a, int lda, const double *b, int ldb,
            double beta, double *c, int ldc);
void cgemmt(char uplo, char transa, char transb, int n, int k,
            float_complex alpha, const float_complex *a, int lda,
            const float_complex *b, int ldb,
            float_complex beta, float_complex *c, int ldc);
void zgemmt(char uplo, char transa, char transb, int n, int k,
            double_complex alpha, const double_complex *a, int lda,
            const double_complex *b, int ldb,
            double_complex beta, double_complex *c, int ldc);

FBR_EXPORT void cblas_sgemmt(char uplo, char transa, char transb, int n, int k,
                  float alpha, const float *a, int lda, const float *b, int ldb,
                  float beta, float *c, int ldc);
FBR_EXPORT void cblas_dgemmt(char uplo, char transa, char transb, int n, int k,
                  double alpha, const double *a, int lda, const double *b, int ldb,
                  double beta, double *c, int ldc);
FBR_EXPORT void cblas_cgemmt(char uplo, char transa, char transb, int n, int k,
                  float_complex alpha, const float_complex *a, int lda,
                  const float_complex *b, int ldb,
                  float_complex beta, float_complex *c, int ldc);
FBR_EXPORT void cblas_zgemmt(char uplo, char transa, char transb, int n, int k,
                  double_complex alpha, const double_complex *a, int lda,
                  const double_complex *b, int ldb,
                  double_complex beta, double_complex *c, int ldc);

/* ====================================================================
   GEMV batch extensions (array-of-pointers and strided forms)
   ==================================================================== */

void sgemv_batch(char trans, int m, int n, float alpha,
                 const float **a, int lda, const float **x, int incx,
                 float beta, float **y, int incy, int batch_count);
void sgemv_batch_(char *trans, int *m, int *n, float *alpha,
                  const float **a, int *lda, const float **x, int *incx,
                  float *beta, float **y, int *incy, int *batch_count);
FBR_EXPORT void cblas_sgemv_batch(char trans, int m, int n, float alpha,
                       const float **a, int lda, const float **x, int incx,
                       float beta, float **y, int incy, int batch_count);
void sgemv_batch_strided(char trans, int m, int n, float alpha,
                         const float *a, int lda, long long stridea,
                         const float *x, int incx, long long stridex,
                         float beta, float *y, int incy, long long stridey, int batch_count);
void sgemv_batch_strided_(char *trans, int *m, int *n, float *alpha,
                          const float *a, int *lda, long long *stridea,
                          const float *x, int *incx, long long *stridex,
                          float *beta, float *y, int *incy, long long *stridey, int *batch_count);
FBR_EXPORT void cblas_sgemv_batch_strided(char trans, int m, int n, float alpha,
                               const float *a, int lda, long long stridea,
                               const float *x, int incx, long long stridex,
                               float beta, float *y, int incy, long long stridey, int batch_count);

void dgemv_batch(char trans, int m, int n, double alpha,
                 const double **a, int lda, const double **x, int incx,
                 double beta, double **y, int incy, int batch_count);
void dgemv_batch_(char *trans, int *m, int *n, double *alpha,
                  const double **a, int *lda, const double **x, int *incx,
                  double *beta, double **y, int *incy, int *batch_count);
FBR_EXPORT void cblas_dgemv_batch(char trans, int m, int n, double alpha,
                       const double **a, int lda, const double **x, int incx,
                       double beta, double **y, int incy, int batch_count);
void dgemv_batch_strided(char trans, int m, int n, double alpha,
                         const double *a, int lda, long long stridea,
                         const double *x, int incx, long long stridex,
                         double beta, double *y, int incy, long long stridey, int batch_count);
void dgemv_batch_strided_(char *trans, int *m, int *n, double *alpha,
                          const double *a, int *lda, long long *stridea,
                          const double *x, int *incx, long long *stridex,
                          double *beta, double *y, int *incy, long long *stridey, int *batch_count);
FBR_EXPORT void cblas_dgemv_batch_strided(char trans, int m, int n, double alpha,
                               const double *a, int lda, long long stridea,
                               const double *x, int incx, long long stridex,
                               double beta, double *y, int incy, long long stridey, int batch_count);

void cgemv_batch(char trans, int m, int n, float _Complex alpha,
                 const float _Complex **a, int lda, const float _Complex **x, int incx,
                 float _Complex beta, float _Complex **y, int incy, int batch_count);
void cgemv_batch_(char *trans, int *m, int *n, float _Complex *alpha,
                  const float _Complex **a, int *lda, const float _Complex **x, int *incx,
                  float _Complex *beta, float _Complex **y, int *incy, int *batch_count);
FBR_EXPORT void cblas_cgemv_batch(char trans, int m, int n, float _Complex alpha,
                       const float _Complex **a, int lda, const float _Complex **x, int incx,
                       float _Complex beta, float _Complex **y, int incy, int batch_count);
void cgemv_batch_strided(char trans, int m, int n, float _Complex alpha,
                         const float _Complex *a, int lda, long long stridea,
                         const float _Complex *x, int incx, long long stridex,
                         float _Complex beta, float _Complex *y, int incy, long long stridey, int batch_count);
void cgemv_batch_strided_(char *trans, int *m, int *n, float _Complex *alpha,
                          const float _Complex *a, int *lda, long long *stridea,
                          const float _Complex *x, int *incx, long long *stridex,
                          float _Complex *beta, float _Complex *y, int *incy, long long *stridey, int *batch_count);
FBR_EXPORT void cblas_cgemv_batch_strided(char trans, int m, int n, float _Complex alpha,
                               const float _Complex *a, int lda, long long stridea,
                               const float _Complex *x, int incx, long long stridex,
                               float _Complex beta, float _Complex *y, int incy, long long stridey, int batch_count);

void zgemv_batch(char trans, int m, int n, double _Complex alpha,
                 const double _Complex **a, int lda, const double _Complex **x, int incx,
                 double _Complex beta, double _Complex **y, int incy, int batch_count);
void zgemv_batch_(char *trans, int *m, int *n, double _Complex *alpha,
                  const double _Complex **a, int *lda, const double _Complex **x, int *incx,
                  double _Complex *beta, double _Complex **y, int *incy, int *batch_count);
FBR_EXPORT void cblas_zgemv_batch(char trans, int m, int n, double _Complex alpha,
                       const double _Complex **a, int lda, const double _Complex **x, int incx,
                       double _Complex beta, double _Complex **y, int incy, int batch_count);
void zgemv_batch_strided(char trans, int m, int n, double _Complex alpha,
                         const double _Complex *a, int lda, long long stridea,
                         const double _Complex *x, int incx, long long stridex,
                         double _Complex beta, double _Complex *y, int incy, long long stridey, int batch_count);
void zgemv_batch_strided_(char *trans, int *m, int *n, double _Complex *alpha,
                          const double _Complex *a, int *lda, long long *stridea,
                          const double _Complex *x, int *incx, long long *stridex,
                          double _Complex *beta, double _Complex *y, int *incy, long long *stridey, int *batch_count);
FBR_EXPORT void cblas_zgemv_batch_strided(char trans, int m, int n, double _Complex alpha,
                               const double _Complex *a, int lda, long long stridea,
                               const double _Complex *x, int incx, long long stridex,
                               double _Complex beta, double _Complex *y, int incy, long long stridey, int batch_count);

/* TRSM batch */
void strsm_batch(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float **a, int lda, float **b, int ldb, int batch_count);
void strsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float *alpha, const float **a, int *lda, float **b, int *ldb, int *batch_count);
FBR_EXPORT void cblas_strsm_batch(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float **a, int lda, float **b, int ldb, int batch_count);
void strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a, int lda, long long stridea, float *b, int ldb, long long strideb, int batch_count);
void strsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float *alpha, const float *a, int *lda, long long *stridea, float *b, int *ldb, long long *strideb, int *batch_count);
FBR_EXPORT void cblas_strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float alpha, const float *a, int lda, long long stridea, float *b, int ldb, long long strideb, int batch_count);
void dtrsm_batch(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double **a, int lda, double **b, int ldb, int batch_count);
void dtrsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double *alpha, const double **a, int *lda, double **b, int *ldb, int *batch_count);
FBR_EXPORT void cblas_dtrsm_batch(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double **a, int lda, double **b, int ldb, int batch_count);
void dtrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double *a, int lda, long long stridea, double *b, int ldb, long long strideb, int batch_count);
void dtrsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double *alpha, const double *a, int *lda, long long *stridea, double *b, int *ldb, long long *strideb, int *batch_count);
FBR_EXPORT void cblas_dtrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, double alpha, const double *a, int lda, long long stridea, double *b, int ldb, long long strideb, int batch_count);
void ctrsm_batch(char side, char uplo, char trans, char diag, int m, int n, float _Complex alpha, const float _Complex **a, int lda, float _Complex **b, int ldb, int batch_count);
void ctrsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float _Complex *alpha, const float _Complex **a, int *lda, float _Complex **b, int *ldb, int *batch_count);
FBR_EXPORT void cblas_ctrsm_batch(char side, char uplo, char trans, char diag, int m, int n, float _Complex alpha, const float _Complex **a, int lda, float _Complex **b, int ldb, int batch_count);
void ctrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float _Complex alpha, const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb, long long strideb, int batch_count);
void ctrsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *lda, long long *stridea, float _Complex *b, int *ldb, long long *strideb, int *batch_count);
FBR_EXPORT void cblas_ctrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, float _Complex alpha, const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb, long long strideb, int batch_count);
void ztrsm_batch(char side, char uplo, char trans, char diag, int m, int n, double _Complex alpha, const double _Complex **a, int lda, double _Complex **b, int ldb, int batch_count);
void ztrsm_batch_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double _Complex *alpha, const double _Complex **a, int *lda, double _Complex **b, int *ldb, int *batch_count);
FBR_EXPORT void cblas_ztrsm_batch(char side, char uplo, char trans, char diag, int m, int n, double _Complex alpha, const double _Complex **a, int lda, double _Complex **b, int ldb, int batch_count);
void ztrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, double _Complex alpha, const double _Complex *a, int lda, long long stridea, double _Complex *b, int ldb, long long strideb, int batch_count);
void ztrsm_batch_strided_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *lda, long long *stridea, double _Complex *b, int *ldb, long long *strideb, int *batch_count);
FBR_EXPORT void cblas_ztrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n, double _Complex alpha, const double _Complex *a, int lda, long long stridea, double _Complex *b, int ldb, long long strideb, int batch_count);

/* SYMM batch */
void ssymm_batch(char side, char uplo, int m, int n, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
void ssymm_batch_(char *side, char *uplo, int *m, int *n, float *alpha, const float **a, int *lda, const float **b, int *ldb, float *beta, float **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_ssymm_batch(char side, char uplo, int m, int n, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
void dsymm_batch(char side, char uplo, int m, int n, double alpha, const double **a, int lda, const double **b, int ldb, double beta, double **c, int ldc, int batch_count);
void dsymm_batch_(char *side, char *uplo, int *m, int *n, double *alpha, const double **a, int *lda, const double **b, int *ldb, double *beta, double **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_dsymm_batch(char side, char uplo, int m, int n, double alpha, const double **a, int lda, const double **b, int ldb, double beta, double **c, int ldc, int batch_count);
void csymm_batch(char side, char uplo, int m, int n, float _Complex alpha, const float _Complex **a, int lda, const float _Complex **b, int ldb, float _Complex beta, float _Complex **c, int ldc, int batch_count);
void csymm_batch_(char *side, char *uplo, int *m, int *n, float _Complex *alpha, const float _Complex **a, int *lda, const float _Complex **b, int *ldb, float _Complex *beta, float _Complex **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_csymm_batch(char side, char uplo, int m, int n, float _Complex alpha, const float _Complex **a, int lda, const float _Complex **b, int ldb, float _Complex beta, float _Complex **c, int ldc, int batch_count);
void zsymm_batch(char side, char uplo, int m, int n, double _Complex alpha, const double _Complex **a, int lda, const double _Complex **b, int ldb, double _Complex beta, double _Complex **c, int ldc, int batch_count);
void zsymm_batch_(char *side, char *uplo, int *m, int *n, double _Complex *alpha, const double _Complex **a, int *lda, const double _Complex **b, int *ldb, double _Complex *beta, double _Complex **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_zsymm_batch(char side, char uplo, int m, int n, double _Complex alpha, const double _Complex **a, int lda, const double _Complex **b, int ldb, double _Complex beta, double _Complex **c, int ldc, int batch_count);

/* SYRK batch */
void ssyrk_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, float beta, float **c, int ldc, int batch_count);
void ssyrk_batch_(char *uplo, char *trans, int *n, int *k, float *alpha, const float **a, int *lda, float *beta, float **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_ssyrk_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, float beta, float **c, int ldc, int batch_count);
void dsyrk_batch(char uplo, char trans, int n, int k, double alpha, const double **a, int lda, double beta, double **c, int ldc, int batch_count);
void dsyrk_batch_(char *uplo, char *trans, int *n, int *k, double *alpha, const double **a, int *lda, double *beta, double **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_dsyrk_batch(char uplo, char trans, int n, int k, double alpha, const double **a, int lda, double beta, double **c, int ldc, int batch_count);
void csyrk_batch(char uplo, char trans, int n, int k, float _Complex alpha, const float _Complex **a, int lda, float _Complex beta, float _Complex **c, int ldc, int batch_count);
void csyrk_batch_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha, const float _Complex **a, int *lda, float _Complex *beta, float _Complex **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_csyrk_batch(char uplo, char trans, int n, int k, float _Complex alpha, const float _Complex **a, int lda, float _Complex beta, float _Complex **c, int ldc, int batch_count);
void zsyrk_batch(char uplo, char trans, int n, int k, double _Complex alpha, const double _Complex **a, int lda, double _Complex beta, double _Complex **c, int ldc, int batch_count);
void zsyrk_batch_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha, const double _Complex **a, int *lda, double _Complex *beta, double _Complex **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_zsyrk_batch(char uplo, char trans, int n, int k, double _Complex alpha, const double _Complex **a, int lda, double _Complex beta, double _Complex **c, int ldc, int batch_count);

/* SYR2K batch */
void ssyr2k_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
void ssyr2k_batch_(char *uplo, char *trans, int *n, int *k, float *alpha, const float **a, int *lda, const float **b, int *ldb, float *beta, float **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_ssyr2k_batch(char uplo, char trans, int n, int k, float alpha, const float **a, int lda, const float **b, int ldb, float beta, float **c, int ldc, int batch_count);
void dsyr2k_batch(char uplo, char trans, int n, int k, double alpha, const double **a, int lda, const double **b, int ldb, double beta, double **c, int ldc, int batch_count);
void dsyr2k_batch_(char *uplo, char *trans, int *n, int *k, double *alpha, const double **a, int *lda, const double **b, int *ldb, double *beta, double **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_dsyr2k_batch(char uplo, char trans, int n, int k, double alpha, const double **a, int lda, const double **b, int ldb, double beta, double **c, int ldc, int batch_count);
void csyr2k_batch(char uplo, char trans, int n, int k, float _Complex alpha, const float _Complex **a, int lda, const float _Complex **b, int ldb, float _Complex beta, float _Complex **c, int ldc, int batch_count);
void csyr2k_batch_(char *uplo, char *trans, int *n, int *k, float _Complex *alpha, const float _Complex **a, int *lda, const float _Complex **b, int *ldb, float _Complex *beta, float _Complex **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_csyr2k_batch(char uplo, char trans, int n, int k, float _Complex alpha, const float _Complex **a, int lda, const float _Complex **b, int ldb, float _Complex beta, float _Complex **c, int ldc, int batch_count);
void zsyr2k_batch(char uplo, char trans, int n, int k, double _Complex alpha, const double _Complex **a, int lda, const double _Complex **b, int ldb, double _Complex beta, double _Complex **c, int ldc, int batch_count);
void zsyr2k_batch_(char *uplo, char *trans, int *n, int *k, double _Complex *alpha, const double _Complex **a, int *lda, const double _Complex **b, int *ldb, double _Complex *beta, double _Complex **c, int *ldc, int *batch_count);
FBR_EXPORT void cblas_zsyr2k_batch(char uplo, char trans, int n, int k, double _Complex alpha, const double _Complex **a, int lda, const double _Complex **b, int ldb, double _Complex beta, double _Complex **c, int ldc, int batch_count);

/* Mixed-precision GEMM extensions */
#include <stdint.h>
FBR_EXPORT void cblas_gemm_bf16bf16f32(int order, int transa, int transb, int m, int n, int k, float alpha, const uint16_t *a, int lda, const uint16_t *b, int ldb, float beta, float *c, int ldc);
FBR_EXPORT void cblas_gemm_f16f16f32(int order, int transa, int transb, int m, int n, int k, float alpha, const uint16_t *a, int lda, const uint16_t *b, int ldb, float beta, float *c, int ldc);
FBR_EXPORT void cblas_gemm_s8s8s32(int order, int transa, int transb, int m, int n, int k, float alpha, const int8_t *a, int lda, const int8_t *b, int ldb, float beta, int32_t *c, int ldc);
FBR_EXPORT void cblas_gemm_s8u8s32(int order, int transa, int transb, int m, int n, int k, float alpha, const int8_t *a, int lda, const uint8_t *b, int ldb, float beta, int32_t *c, int ldc);
FBR_EXPORT void cblas_gemm_e4m3e4m3f32(int order, int transa, int transb, int m, int n, int k, float alpha, const uint8_t *a, int lda, const uint8_t *b, int ldb, float beta, float *c, int ldc);
FBR_EXPORT void cblas_gemm_e5m2e5m2f32(int order, int transa, int transb, int m, int n, int k, float alpha, const uint8_t *a, int lda, const uint8_t *b, int ldb, float beta, float *c, int ldc);

/* Batched GEMM (single-set: uniform m/n/k/lda/ldb/ldc, flat strided buffers) */
FBR_EXPORT void cblas_sgemm_batch(int order, char transa, char transb, int m, int n, int k, float alpha, const float *a,
                                  int lda, const float *b, int ldb, float beta, float *c, int ldc, int batch_count);
FBR_EXPORT void cblas_sgemm_batch_strided(int order, char transa, char transb, int m, int n, int k, float alpha,
                                          const float *a, int lda, long long stridea, const float *b, int ldb,
                                          long long strideb, float beta, float *c, int ldc, long long stridec,
                                          int batch_count);
FBR_EXPORT void cblas_dgemm_batch(int order, char transa, char transb, int m, int n, int k, double alpha,
                                  const double *a, int lda, const double *b, int ldb, double beta, double *c, int ldc,
                                  int batch_count);
FBR_EXPORT void cblas_dgemm_batch_strided(int order, char transa, char transb, int m, int n, int k, double alpha,
                                          const double *a, int lda, long long stridea, const double *b, int ldb,
                                          long long strideb, double beta, double *c, int ldc, long long stridec,
                                          int batch_count);
FBR_EXPORT void cblas_cgemm_batch(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                                  const float _Complex *a, int lda, const float _Complex *b, int ldb,
                                  float _Complex beta, float _Complex *c, int ldc, int batch_count);
FBR_EXPORT void cblas_cgemm_batch_strided(int order, char transa, char transb, int m, int n, int k,
                                          float _Complex alpha, const float _Complex *a, int lda, long long stridea,
                                          const float _Complex *b, int ldb, long long strideb, float _Complex beta,
                                          float _Complex *c, int ldc, long long stridec, int batch_count);
FBR_EXPORT void cblas_zgemm_batch(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                                  const double _Complex *a, int lda, const double _Complex *b, int ldb,
                                  double _Complex beta, double _Complex *c, int ldc, int batch_count);
FBR_EXPORT void cblas_zgemm_batch_strided(int order, char transa, char transb, int m, int n, int k,
                                          double _Complex alpha, const double _Complex *a, int lda, long long stridea,
                                          const double _Complex *b, int ldb, long long strideb, double _Complex beta,
                                          double _Complex *c, int ldc, long long stridec, int batch_count);

/* Batched GEMM3M */
FBR_EXPORT void cblas_sgemm3m_batch(int order, char transa, char transb, int m, int n, int k, float alpha,
                                    const float *a, int lda, const float *b, int ldb, float beta, float *c, int ldc,
                                    int batch_count);
FBR_EXPORT void cblas_sgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k, float alpha,
                                            const float *a, int lda, long long stridea, const float *b, int ldb,
                                            long long strideb, float beta, float *c, int ldc, long long stridec,
                                            int batch_count);
FBR_EXPORT void cblas_dgemm3m_batch(int order, char transa, char transb, int m, int n, int k, double alpha,
                                    const double *a, int lda, const double *b, int ldb, double beta, double *c, int ldc,
                                    int batch_count);
FBR_EXPORT void cblas_dgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k, double alpha,
                                            const double *a, int lda, long long stridea, const double *b, int ldb,
                                            long long strideb, double beta, double *c, int ldc, long long stridec,
                                            int batch_count);
FBR_EXPORT void cblas_cgemm3m_batch(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                                    const float _Complex *a, int lda, const float _Complex *b, int ldb,
                                    float _Complex beta, float _Complex *c, int ldc, int batch_count);
FBR_EXPORT void cblas_cgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k,
                                            float _Complex alpha, const float _Complex *a, int lda, long long stridea,
                                            const float _Complex *b, int ldb, long long strideb, float _Complex beta,
                                            float _Complex *c, int ldc, long long stridec, int batch_count);
FBR_EXPORT void cblas_zgemm3m_batch(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                                    const double _Complex *a, int lda, const double _Complex *b, int ldb,
                                    double _Complex beta, double _Complex *c, int ldc, int batch_count);
FBR_EXPORT void cblas_zgemm3m_batch_strided(int order, char transa, char transb, int m, int n, int k,
                                            double _Complex alpha, const double _Complex *a, int lda, long long stridea,
                                            const double _Complex *b, int ldb, long long strideb, double _Complex beta,
                                            double _Complex *c, int ldc, long long stridec, int batch_count);

/* Plain-stem batch GEMM (judge_op_ids.h canonical names) */
FBR_EXPORT void sgemm_batch(char transa, char transb, int m, int n, int k, float alpha, const float *a, int lda,
                            const float *b, int ldb, float beta, float *c, int ldc, int batch_count);
FBR_EXPORT void dgemm_batch(char transa, char transb, int m, int n, int k, double alpha, const double *a, int lda,
                            const double *b, int ldb, double beta, double *c, int ldc, int batch_count);
FBR_EXPORT void cgemm_batch(char transa, char transb, int m, int n, int k, float _Complex alpha,
                            const float _Complex *a, int lda, const float _Complex *b, int ldb, float _Complex beta,
                            float _Complex *c, int ldc, int batch_count);
FBR_EXPORT void zgemm_batch(char transa, char transb, int m, int n, int k, double _Complex alpha,
                            const double _Complex *a, int lda, const double _Complex *b, int ldb, double _Complex beta,
                            double _Complex *c, int ldc, int batch_count);

/* Plain-stem strided batched GEMM (judge_op_ids.h canonical names) */
FBR_EXPORT void sgemm_strided(int layout, int transa, int transb, int m, int n, int k, float alpha, const float *A,
                              int lda, long long strideA, const float *B, int ldb, long long strideB, float beta,
                              float *C, int ldc, long long strideC, int batch_count);
FBR_EXPORT void dgemm_strided(int layout, int transa, int transb, int m, int n, int k, double alpha, const double *A,
                              int lda, long long strideA, const double *B, int ldb, long long strideB, double beta,
                              double *C, int ldc, long long strideC, int batch_count);
FBR_EXPORT void cgemm_strided(int layout, int transa, int transb, int m, int n, int k, float _Complex alpha,
                              const float _Complex *A, int lda, long long strideA, const float _Complex *B, int ldb,
                              long long strideB, float _Complex beta, float _Complex *C, int ldc, long long strideC,
                              int batch_count);
FBR_EXPORT void zgemm_strided(int layout, int transa, int transb, int m, int n, int k, double _Complex alpha,
                              const double _Complex *A, int lda, long long strideA, const double _Complex *B, int ldb,
                              long long strideB, double _Complex beta, double _Complex *C, int ldc, long long strideC,
                              int batch_count);

/* Batched DGMM (diagonal matrix multiply) */
FBR_EXPORT void cblas_sdgmm_batch(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b,
                                  int ldb, int batch_count);
FBR_EXPORT void cblas_sdgmm_batch_strided(char side, int m, int n, const float *a, int lda, long long stride_a,
                                          const float *x, int incx, long long stride_x, float *b, int ldb,
                                          long long stride_b, int batch_count);
FBR_EXPORT void cblas_ddgmm_batch(char side, int m, int n, const double *a, int lda, const double *x, int incx,
                                  double *b, int ldb, int batch_count);
FBR_EXPORT void cblas_ddgmm_batch_strided(char side, int m, int n, const double *a, int lda, long long stride_a,
                                          const double *x, int incx, long long stride_x, double *b, int ldb,
                                          long long stride_b, int batch_count);
FBR_EXPORT void cblas_cdgmm_batch(char side, int m, int n, const float _Complex *a, int lda, const float _Complex *x,
                                  int incx, float _Complex *b, int ldb, int batch_count);
FBR_EXPORT void cblas_cdgmm_batch_strided(char side, int m, int n, const float _Complex *a, int lda, long long stride_a,
                                          const float _Complex *x, int incx, long long stride_x, float _Complex *b,
                                          int ldb, long long stride_b, int batch_count);
FBR_EXPORT void cblas_zdgmm_batch(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                                  int incx, double _Complex *b, int ldb, int batch_count);
FBR_EXPORT void cblas_zdgmm_batch_strided(char side, int m, int n, const double _Complex *a, int lda,
                                          long long stride_a, const double _Complex *x, int incx, long long stride_x,
                                          double _Complex *b, int ldb, long long stride_b, int batch_count);

/* GEMM pack / compute */
#include <stddef.h>
FBR_EXPORT int cblas_sgemm_pack_get_size(int identifier, int m, int n, int k);
FBR_EXPORT void cblas_sgemm_pack(int order, int identifier, int trans, int m, int n, int k, float alpha,
                                 const float *src, int pld, float *dest);
FBR_EXPORT void cblas_sgemm_compute(int order, int transa, int transb, int m, int n, int k, const float *a, int lda,
                                    const float *b, int ldb, float beta, float *c, int ldc);
FBR_EXPORT int cblas_dgemm_pack_get_size(int identifier, int m, int n, int k);
FBR_EXPORT void cblas_dgemm_pack(int order, int identifier, int trans, int m, int n, int k, double alpha,
                                 const double *src, int pld, double *dest);
FBR_EXPORT void cblas_dgemm_compute(int order, int transa, int transb, int m, int n, int k, const double *a, int lda,
                                    const double *b, int ldb, double beta, double *c, int ldc);
FBR_EXPORT int cblas_cgemm_pack_get_size(int identifier, int m, int n, int k);
FBR_EXPORT void cblas_cgemm_pack(int order, int identifier, int trans, int m, int n, int k, float _Complex alpha,
                                 const float _Complex *src, int pld, float _Complex *dest);
FBR_EXPORT void cblas_cgemm_compute(int order, int transa, int transb, int m, int n, int k, const float _Complex *a,
                                    int lda, const float _Complex *b, int ldb, float _Complex beta, float _Complex *c,
                                    int ldc);
FBR_EXPORT int cblas_zgemm_pack_get_size(int identifier, int m, int n, int k);
FBR_EXPORT void cblas_zgemm_pack(int order, int identifier, int trans, int m, int n, int k, double _Complex alpha,
                                 const double _Complex *src, int pld, double _Complex *dest);
FBR_EXPORT void cblas_zgemm_compute(int order, int transa, int transb, int m, int n, int k, const double _Complex *a,
                                    int lda, const double _Complex *b, int ldb, double _Complex beta,
                                    double _Complex *c, int ldc);

#ifdef __cplusplus
}
#endif

#endif /* BLAS_L3_REFERENCE_H */

