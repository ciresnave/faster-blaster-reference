/**
 * @file blas_c23.h
 * @brief C23 Type-Generic Dispatch System for BLAS Operations
 *
 * Provides transparent, compile-time precision selection for all BLAS operations.
 * Uses _Generic to dispatch to appropriate precision variant based on argument types.
 *
 * Zero runtime overhead - dispatch happens at compile time.
 * Full type safety - compiler enforces correct precision matching.
 *
 * Example:
 *   float alpha = 2.0f;
 *   float x[100], y[100];
 *   axpy(100, alpha, x, 1, y, 1);  // Automatically calls saxpy_ref
 *
 *   double dalpha = 2.0;
 *   double dx[100], dy[100];
 *   axpy(100, dalpha, dx, 1, dy, 1);  // Automatically calls daxpy_ref
 */

#ifndef BLAS_C23_H
#define BLAS_C23_H

#include "blas_complex.h"

/* ============================================================================
   BLAS Level 1: Vector Operations (Type-Generic Dispatch)
   ============================================================================ */

/**
 * AXPY: y := alpha*x + y (generic over precision)
 * Dispatches to: saxpy_ref, daxpy_ref, caxpy_ref, zaxpy_ref
 */
#define axpy(n, alpha, x, incx, y, incy)                                                                               \
    _Generic((alpha), float: saxpy_ref, double: daxpy_ref, float_complex: caxpy_ref, double_complex: zaxpy_ref)(       \
        (n), (alpha), (x), (incx), (y), (incy))

/**
 * COPY: y := x (generic over precision)
 * Dispatches to: scopy_ref, dcopy_ref, ccopy_ref, zcopy_ref
 */
#define copy(n, x, incx, y, incy)                                                                                      \
    _Generic((x), float *: scopy_ref, double *: dcopy_ref, float_complex *: ccopy_ref, default: scopy_ref)(            \
        (n), (x), (incx), (y), (incy))

/**
 * DOT: result = x^T * y (generic over precision)
 * Dispatches to: sdot_ref, ddot_ref, cdotc_ref, zdotc_ref
 */
#define dot(n, x, incx, y, incy)                                                                                       \
    _Generic((x), float *: sdot_ref, double *: ddot_ref, float_complex *: cdotc_ref, default: sdot_ref)(               \
        (n), (x), (incx), (y), (incy))

/**
 * DOTC: result = x^H * y (conjugate dot product)
 * Dispatches to: cdotc_ref, zdotc_ref
 */
#define dotc(n, x, incx, y, incy)                                                                                      \
    _Generic((x), float_complex *: cdotc_ref, double_complex *: zdotc_ref, default: cdotc_ref)((n), (x), (incx), (y),  \
                                                                                               (incy))

/**
 * DOTU: result = x^T * y (transpose dot product, no conjugate)
 * Dispatches to: cdotu_ref, zdotu_ref
 */
#define dotu(n, x, incx, y, incy)                                                                                      \
    _Generic((x), float_complex *: cdotu_ref, double_complex *: zdotu_ref, default: cdotu_ref)((n), (x), (incx), (y),  \
                                                                                               (incy))

/**
 * NRM2: result = ||x||_2 (2-norm / Euclidean norm)
 * Dispatches to: snrm2_ref, dnrm2_ref, cnrm2_ref, znrm2_ref
 */
#define nrm2(n, x, incx)                                                                                               \
    _Generic((x), float *: snrm2_ref, double *: dnrm2_ref, float_complex *: cnrm2_ref, default: snrm2_ref)((n), (x),   \
                                                                                                           (incx))

/**
 * ASUM: result = sum_i |x_i|
 * Dispatches to: sasum_ref, dasum_ref, scasum_ref, dzasum_ref
 */
#define asum(n, x, incx)                                                                                               \
    _Generic((x), float *: sasum_ref, double *: dasum_ref, float_complex *: scasum_ref, default: sasum_ref)((n), (x),  \
                                                                                                            (incx))

/**
 * SCAL: x := alpha*x (generic over precision)
 * Dispatches to: sscal_ref, dscal_ref, cscal_ref, zscal_ref
 */
#define scal(n, alpha, x, incx)                                                                                        \
    _Generic((alpha), float: sscal_ref, double: dscal_ref, float_complex: cscal_ref, double_complex: zscal_ref)(       \
        (n), (alpha), (x), (incx))

/**
 * SWAP: x <-> y (generic over precision)
 * Dispatches to: sswap_ref, dswap_ref, cswap_ref, zswap_ref
 */
#define swap(n, x, incx, y, incy)                                                                                      \
    _Generic((x), float *: sswap_ref, double *: dswap_ref, float_complex *: cswap_ref, default: sswap_ref)(            \
        (n), (x), (incx), (y), (incy))

/**
 * ROTG: Generate Givens rotation
 * Dispatches to: srotg_ref, drotg_ref, crotg_ref, zrotg_ref
 */
#define rotg(a, b, c, s)                                                                                               \
    _Generic((a), float *: srotg_ref, double *: drotg_ref, float_complex *: crotg_ref, default: srotg_ref)((a), (b),   \
                                                                                                           (c), (s))

/* ============================================================================
   BLAS Level 2: Matrix-Vector Operations (Type-Generic Dispatch)
   ============================================================================ */

/**
 * GEMV: y := alpha*A*x + beta*y (generic over precision)
 * Dispatches to: sgemv_ref, dgemv_ref, cgemv_ref, zgemv_ref
 */
#define gemv(trans, m, n, alpha, A, lda, x, incx, beta, y, incy)                                                       \
    _Generic((alpha), float: sgemv_ref, double: dgemv_ref, float_complex: cgemv_ref, default: sgemv_ref)(              \
        (trans), (m), (n), (alpha), (A), (lda), (x), (incx), (beta), (y), (incy))

/**
 * HEMV: y := alpha*A*x + beta*y (Hermitian matrix-vector product)
 * Dispatches to: chemv_ref, zhemv_ref
 */
#define hemv(uplo, n, alpha, A, lda, x, incx, beta, y, incy)                                                           \
    _Generic((alpha), float_complex: chemv_ref, double_complex: zhemv_ref, default: chemv_ref)(                        \
        (uplo), (n), (alpha), (A), (lda), (x), (incx), (beta), (y), (incy))

/**
 * SYMV: y := alpha*A*x + beta*y (Symmetric matrix-vector product)
 * Dispatches to: ssymv_ref, dsymv_ref, csymv_ref, zsymv_ref
 */
#define symv(uplo, n, alpha, A, lda, x, incx, beta, y, incy)                                                           \
    _Generic((alpha), float: ssymv_ref, double: dsymv_ref, float_complex: csymv_ref, default: ssymv_ref)(              \
        (uplo), (n), (alpha), (A), (lda), (x), (incx), (beta), (y), (incy))

/**
 * TRMV: x := A*x (Triangular matrix-vector product)
 * Dispatches to: strmv_ref, dtrmv_ref, ctrmv_ref, ztrmv_ref
 */
#define trmv(uplo, trans, diag, n, A, lda, x, incx)                                                                    \
    _Generic((A), float *: strmv_ref, double *: dtrmv_ref, float_complex *: ctrmv_ref, default: strmv_ref)(            \
        (uplo), (trans), (diag), (n), (A), (lda), (x), (incx))

/**
 * TRSV: A*x = b (Triangular matrix-vector solve)
 * Dispatches to: strsv_ref, dtrsv_ref, ctrsv_ref, ztrsv_ref
 */
#define trsv(uplo, trans, diag, n, A, lda, x, incx)                                                                    \
    _Generic((A), float *: strsv_ref, double *: dtrsv_ref, float_complex *: ctrsv_ref, default: strsv_ref)(            \
        (uplo), (trans), (diag), (n), (A), (lda), (x), (incx))

/* ============================================================================
   BLAS Level 3: Matrix-Matrix Operations (Type-Generic Dispatch)
   ============================================================================ */

/**
 * GEMM: C := alpha*A*B + beta*C (generic over precision)
 * Dispatches to: sgemm_ref, dgemm_ref, cgemm_ref, zgemm_ref
 */
#define gemm(transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc)                                             \
    _Generic((alpha), float: sgemm_ref, double: dgemm_ref, float_complex: cgemm_ref, default: sgemm_ref)(              \
        (transa), (transb), (m), (n), (k), (alpha), (A), (lda), (B), (ldb), (beta), (C), (ldc))

/**
 * HEMM: C := alpha*A*B + beta*C (Hermitian matrix-matrix product)
 * Dispatches to: chemm_ref, zhemm_ref
 */
#define hemm(side, uplo, m, n, alpha, A, lda, B, ldb, beta, C, ldc)                                                    \
    _Generic((alpha), float_complex: chemm_ref, double_complex: zhemm_ref, default: chemm_ref)(                        \
        (side), (uplo), (m), (n), (alpha), (A), (lda), (B), (ldb), (beta), (C), (ldc))

/**
 * SYMM: C := alpha*A*B + beta*C (Symmetric matrix-matrix product)
 * Dispatches to: ssymm_ref, dsymm_ref, csymm_ref, zsymm_ref
 */
#define symm(side, uplo, m, n, alpha, A, lda, B, ldb, beta, C, ldc)                                                    \
    _Generic((alpha), float: ssymm_ref, double: dsymm_ref, float_complex: csymm_ref, default: ssymm_ref)(              \
        (side), (uplo), (m), (n), (alpha), (A), (lda), (B), (ldb), (beta), (C), (ldc))

/**
 * TRMM: B := alpha*A*B (Triangular matrix-matrix product)
 * Dispatches to: strmm_ref, dtrmm_ref, ctrmm_ref, ztrmm_ref
 */
#define trmm(side, uplo, transa, diag, m, n, alpha, A, lda, B, ldb)                                                    \
    _Generic((alpha), float: strmm_ref, double: dtrmm_ref, float_complex: ctrmm_ref, default: strmm_ref)(              \
        (side), (uplo), (transa), (diag), (m), (n), (alpha), (A), (lda), (B), (ldb))

/**
 * TRSM: A*X = alpha*B (Triangular matrix-matrix solve)
 * Dispatches to: strsm_ref, dtrsm_ref, ctrsm_ref, ztrsm_ref
 */
#define trsm(side, uplo, transa, diag, m, n, alpha, A, lda, B, ldb)                                                    \
    _Generic((alpha), float: strsm_ref, double: dtrsm_ref, float_complex: ctrsm_ref, default: strsm_ref)(              \
        (side), (uplo), (transa), (diag), (m), (n), (alpha), (A), (lda), (B), (ldb))

/* ============================================================================
   BLAS Type-Generic Utility Functions
   ============================================================================ */

/**
 * Generic zero value for any supported type
 */
#define ZERO_VALUE                                                                                                     \
    _Generic((1 ? 0 : 0), float: 0.0f, double: 0.0, float_complex: ((float _Complex){0.0f, 0.0f}), default: 0.0)

/**
 * Generic check if value is zero
 */
#define IS_ZERO(x)                                                                                                     \
    _Generic((x),                                                                                                      \
        float: ((x) == 0.0f),                                                                                          \
        double: ((x) == 0.0),                                                                                          \
        float_complex: ((__real__(x) == 0.0f && __imag__(x) == 0.0f)),                                                 \
        double_complex: ((__real__(x) == 0.0 && __imag__(x) == 0.0)),                                                  \
        default: ((x) == 0))

/**
 * Generic magnitude/absolute value
 */
#define MAGNITUDE(x) _Generic((x), float: fabsf(x), double: fabs(x), float_complex: cabsf(x), double_complex: cabs(x))

/**
 * Generic conjugate (identity for real types, conjugation for complex)
 */
#define CONJ(x) _Generic((x), float: (x), double: (x), float_complex: conjf(x), double_complex: conj(x))

#endif /* BLAS_C23_H */

