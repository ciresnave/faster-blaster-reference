/**
 * @file gemm_strided.c
 * @brief Strided batched GEMM reference implementations (C ABI, plain stem).
 *
 * These functions are exported with their plain stem names so that
 * fb_classify_symbol() matches them directly via the plain-stem fallback:
 *   "sgemm_strided" -> FB_OP_SGEMM_STRIDED (127)
 *   "dgemm_strided" -> FB_OP_DGEMM_STRIDED (128)
 *   "cgemm_strided" -> FB_OP_CGEMM_STRIDED (129)
 *   "zgemm_strided" -> FB_OP_ZGEMM_STRIDED (130)
 *
 * Reference implementation: loop over batch_count, call single GEMM each time.
 */

#include <blas_reference.h>

/* cblas_*gemm declarations are pulled in by blas_reference.h above */

/* -------------------------------------------------------------------------
 * SGEMM_STRIDED — single-precision strided batched GEMM
 * C[i] := alpha * op(A[i]) * op(B[i]) + beta * C[i]
 * where A[i] = A + i*strideA, etc.
 * -------------------------------------------------------------------------*/
FBR_EXPORT void sgemm_strided(int layout, int transa, int transb, int m, int n, int k, float alpha, const float *A,
                              int lda, long long strideA, const float *B, int ldb, long long strideB, float beta,
                              float *C, int ldc, long long strideC, int batch_count) {
    for (int i = 0; i < batch_count; i++) {
        cblas_sgemm(layout, transa, transb, m, n, k, alpha, A + (i * strideA), lda, B + (i * strideB), ldb, beta,
                    C + (i * strideC), ldc);
    }
}

/* -------------------------------------------------------------------------
 * DGEMM_STRIDED — double-precision strided batched GEMM
 * -------------------------------------------------------------------------*/
FBR_EXPORT void dgemm_strided(int layout, int transa, int transb, int m, int n, int k, double alpha, const double *A,
                              int lda, long long strideA, const double *B, int ldb, long long strideB, double beta,
                              double *C, int ldc, long long strideC, int batch_count) {
    for (int i = 0; i < batch_count; i++) {
        cblas_dgemm(layout, transa, transb, m, n, k, alpha, A + (i * strideA), lda, B + (i * strideB), ldb, beta,
                    C + (i * strideC), ldc);
    }
}

/* -------------------------------------------------------------------------
 * CGEMM_STRIDED — single-complex strided batched GEMM
 * -------------------------------------------------------------------------*/
FBR_EXPORT void cgemm_strided(int layout, int transa, int transb, int m, int n, int k, float_complex alpha,
                              const float_complex *A, int lda, long long strideA, const float_complex *B, int ldb,
                              long long strideB, float_complex beta, float_complex *C, int ldc, long long strideC,
                              int batch_count) {
    for (int i = 0; i < batch_count; i++) {
        cblas_cgemm(layout, transa, transb, m, n, k, alpha, A + (i * strideA), lda, B + (i * strideB), ldb, beta,
                    C + (i * strideC), ldc);
    }
}

/* -------------------------------------------------------------------------
 * ZGEMM_STRIDED — double-complex strided batched GEMM
 * -------------------------------------------------------------------------*/
FBR_EXPORT void zgemm_strided(int layout, int transa, int transb, int m, int n, int k, double_complex alpha,
                              const double_complex *A, int lda, long long strideA, const double_complex *B, int ldb,
                              long long strideB, double_complex beta, double_complex *C, int ldc, long long strideC,
                              int batch_count) {
    for (int i = 0; i < batch_count; i++) {
        cblas_zgemm(layout, transa, transb, m, n, k, alpha, A + (i * strideA), lda, B + (i * strideB), ldb, beta,
                    C + (i * strideC), ldc);
    }
}
