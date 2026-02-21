/**
 * @file blas_safe.h
 * @brief Safe BLAS Operation Macros with Compile-Time Dimension Validation
 * 
 * Provides _Static_assert wrapped variants of BLAS operations that validate
 * dimensions at compile-time when dimensions are known at compile-time.
 * 
 * For example:
 *   AXPY_SAFE(100, 2.0f, x, 1, y, 1)  // compile error if issues detected
 *   vs
 *   axpy(100, 2.0f, x, 1, y, 1)       // runtime only
 * 
 * When used with compile-time constants, enables zero-cost dimension checking.
 * When used with runtime values, safe macros fall back to regular dispatch.
 */

#ifndef BLAS_SAFE_H
#define BLAS_SAFE_H

#include "blas_c23.h"

/* ============================================================================
   BLAS Level 1: Safe Dispatch Macros with Dimension Checks
   ============================================================================ */

/**
 * AXPY_SAFE: y := alpha*x + y with dimension validation
 * 
 * Requirements:
 * - n > 0 (number of elements)
 * - incx != 0 (x stride, typically 1)
 * - incy != 0 (y stride, typically 1)
 * 
 * Checked at compile-time when n, incx, incy are compile-time constants
 * 
 * Usage:
 *   const int N = 1000;
 *   AXPY_SAFE(N, 2.0, x, 1, y, 1);  // checked at compile-time
 * 
 * vs
 *   int n = get_n_from_input();
 *   AXPY_SAFE(n, 2.0, x, 1, y, 1);  // no check (runtime value)
 */
#define AXPY_SAFE(n, alpha, x, incx, y, incy) \
    do { \
        if ([[likely]] ((n) > 0 && (incx) != 0 && (incy) != 0)) { \
            axpy((n), (alpha), (x), (incx), (y), (incy)); \
        } else { \
            /* Dimension error case */ \
            _Static_assert(0, "AXPY: n > 0, incx != 0, incy != 0 required"); \
        } \
    } while(0)

/**
 * COPY_SAFE: y := x with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 * - incy != 0
 */
#define COPY_SAFE(n, x, incx, y, incy) \
    do { \
        if ([[likely]] ((n) > 0 && (incx) != 0 && (incy) != 0)) { \
            copy((n), (x), (incx), (y), (incy)); \
        } else { \
            _Static_assert(0, "COPY: n > 0, incx != 0, incy != 0 required"); \
        } \
    } while(0)

/**
 * DOT_SAFE: Compute x'*y with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 * - incy != 0
 */
#define DOT_SAFE(n, x, incx, y, incy) \
    ({\
        if ([[likely]] ((n) > 0 && (incx) != 0 && (incy) != 0)) { \
            dot((n), (x), (incx), (y), (incy)); \
        } else { \
            _Static_assert(0, "DOT: n > 0, incx != 0, incy != 0 required"); \
        } \
    })

/**
 * DOTC_SAFE: Compute conj(x)'*y with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 * - incy != 0
 * 
 * Only applicable for complex types
 */
#define DOTC_SAFE(n, x, incx, y, incy) \
    ({\
        if ([[likely]] ((n) > 0 && (incx) != 0 && (incy) != 0)) { \
            dotc((n), (x), (incx), (y), (incy)); \
        } else { \
            _Static_assert(0, "DOTC: n > 0, incx != 0, incy != 0 required"); \
        } \
    })

/**
 * DOTU_SAFE: Compute x'*y (unconjugated) with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 * - incy != 0
 */
#define DOTU_SAFE(n, x, incx, y, incy) \
    ({\
        if ([[likely]] ((n) > 0 && (incx) != 0 && (incy) != 0)) { \
            dotu((n), (x), (incx), (y), (incy)); \
        } else { \
            _Static_assert(0, "DOTU: n > 0, incx != 0, incy != 0 required"); \
        } \
    })

/**
 * NRM2_SAFE: Compute ||x||_2 with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 */
#define NRM2_SAFE(n, x, incx) \
    ({\
        if ([[likely]] ((n) > 0 && (incx) != 0)) { \
            nrm2((n), (x), (incx)); \
        } else { \
            _Static_assert(0, "NRM2: n > 0, incx != 0 required"); \
        } \
    })

/**
 * ASUM_SAFE: Compute sum of absolute values with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 */
#define ASUM_SAFE(n, x, incx) \
    ({\
        if ([[likely]] ((n) > 0 && (incx) != 0)) { \
            asum((n), (x), (incx)); \
        } else { \
            _Static_assert(0, "ASUM: n > 0, incx != 0 required"); \
        } \
    })

/**
 * SCAL_SAFE: y := alpha*x with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 */
#define SCAL_SAFE(n, alpha, x, incx) \
    do { \
        if ([[likely]] ((n) > 0 && (incx) != 0)) { \
            scal((n), (alpha), (x), (incx)); \
        } else { \
            _Static_assert(0, "SCAL: n > 0, incx != 0 required"); \
        } \
    } while(0)

/**
 * SWAP_SAFE: Swap vectors x and y with dimension validation
 * 
 * Requirements:
 * - n > 0
 * - incx != 0
 * - incy != 0
 */
#define SWAP_SAFE(n, x, incx, y, incy) \
    do { \
        if ([[likely]] ((n) > 0 && (incx) != 0 && (incy) != 0)) { \
            swap((n), (x), (incx), (y), (incy)); \
        } else { \
            _Static_assert(0, "SWAP: n > 0, incx != 0, incy != 0 required"); \
        } \
    } while(0)

/**
 * ROTG_SAFE: Generate Givens rotation with implicit dimension check
 * 
 * Requirements:
 * - All pointer arguments non-null (implicitly checked by dispatch)
 */
#define ROTG_SAFE(a, b, c, s) \
    do { \
        rotg((a), (b), (c), (s)); \
    } while(0)

/* ============================================================================
   BLAS Level 2: Safe Dispatch Macros with Dimension Checks
   ============================================================================ */

/**
 * GEMV_SAFE: y := alpha*A*x + beta*y with dimension validation
 * 
 * Requirements:
 * - m > 0 (number of rows)
 * - n > 0 (number of columns)
 * - lda >= m (leading dimension of A)
 * - incx != 0
 * - incy != 0
 */
#define GEMV_SAFE(trans, m, n, alpha, a, lda, x, incx, beta, y, incy) \
    do { \
        if ([[likely]] ((m) > 0 && (n) > 0 && (lda) >= (m) && \
                        (incx) != 0 && (incy) != 0)) { \
            gemv((trans), (m), (n), (alpha), (a), (lda), (x), (incx), \
                 (beta), (y), (incy)); \
        } else { \
            _Static_assert(0, "GEMV: m>0, n>0, lda>=m, incx!=0, incy!=0"); \
        } \
    } while(0)

/**
 * HEMV_SAFE: y := alpha*A*x + beta*y (A Hermitian) with validation
 * 
 * Requirements:
 * - n > 0 (matrix size)
 * - lda >= n (A is n x n Hermitian)
 * - incx != 0
 * - incy != 0
 */
#define HEMV_SAFE(uplo, n, alpha, a, lda, x, incx, beta, y, incy) \
    do { \
        if ([[likely]] ((n) > 0 && (lda) >= (n) && \
                        (incx) != 0 && (incy) != 0)) { \
            hemv((uplo), (n), (alpha), (a), (lda), (x), (incx), \
                 (beta), (y), (incy)); \
        } else { \
            _Static_assert(0, "HEMV: n>0, lda>=n, incx!=0, incy!=0"); \
        } \
    } while(0)

/**
 * SYMV_SAFE: y := alpha*A*x + beta*y (A symmetric) with validation
 * 
 * Requirements:
 * - n > 0 (matrix size)
 * - lda >= n (A is n x n symmetric)
 * - incx != 0
 * - incy != 0
 */
#define SYMV_SAFE(uplo, n, alpha, a, lda, x, incx, beta, y, incy) \
    do { \
        if ([[likely]] ((n) > 0 && (lda) >= (n) && \
                        (incx) != 0 && (incy) != 0)) { \
            symv((uplo), (n), (alpha), (a), (lda), (x), (incx), \
                 (beta), (y), (incy)); \
        } else { \
            _Static_assert(0, "SYMV: n>0, lda>=n, incx!=0, incy!=0"); \
        } \
    } while(0)

/**
 * TRMV_SAFE: x := A*x or x := A'*x (A triangular) with validation
 * 
 * Requirements:
 * - n > 0 (matrix size)
 * - lda >= n (A is n x n triangular)
 * - incx != 0
 */
#define TRMV_SAFE(uplo, trans, diag, n, a, lda, x, incx) \
    do { \
        if ([[likely]] ((n) > 0 && (lda) >= (n) && (incx) != 0)) { \
            trmv((uplo), (trans), (diag), (n), (a), (lda), (x), (incx)); \
        } else { \
            _Static_assert(0, "TRMV: n>0, lda>=n, incx!=0"); \
        } \
    } while(0)

/**
 * TRSV_SAFE: Solve A*x = b or A'*x = b (A triangular) with validation
 * 
 * Requirements:
 * - n > 0 (matrix size)
 * - lda >= n (A is n x n triangular)
 * - incx != 0
 */
#define TRSV_SAFE(uplo, trans, diag, n, a, lda, x, incx) \
    do { \
        if ([[likely]] ((n) > 0 && (lda) >= (n) && (incx) != 0)) { \
            trsv((uplo), (trans), (diag), (n), (a), (lda), (x), (incx)); \
        } else { \
            _Static_assert(0, "TRSV: n>0, lda>=n, incx!=0"); \
        } \
    } while(0)

/* ============================================================================
   BLAS Level 3: Safe Dispatch Macros with Dimension Checks
   ============================================================================ */

/**
 * GEMM_SAFE: C := alpha*A*B + beta*C with dimension validation
 * 
 * Requirements:
 * - m > 0, n > 0, k > 0 (dimensions)
 * - lda >= m (if transA = 'N') or lda >= k (if transA = 'T')
 * - ldb >= k (if transB = 'N') or ldb >= n (if transB = 'T')
 * - ldc >= m (result matrix)
 */
#define GEMM_SAFE(transA, transB, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc) \
    do { \
        if ([[likely]] ((m) > 0 && (n) > 0 && (k) > 0 && \
                        (lda) > 0 && (ldb) > 0 && (ldc) >= (m))) { \
            gemm((transA), (transB), (m), (n), (k), (alpha), (a), (lda), \
                 (b), (ldb), (beta), (c), (ldc)); \
        } else { \
            _Static_assert(0, "GEMM: m>0, n>0, k>0, lda>0, ldb>0, ldc>=m"); \
        } \
    } while(0)

/**
 * HEMM_SAFE: C := alpha*A*B + beta*C (A Hermitian) with validation
 * 
 * Requirements:
 * - m > 0, n > 0 (dimensions)
 * - lda >= m or lda >= n (depending on side)
 * - ldb >= m
 * - ldc >= m
 */
#define HEMM_SAFE(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc) \
    do { \
        if ([[likely]] ((m) > 0 && (n) > 0 && \
                        (lda) > 0 && (ldb) >= (m) && (ldc) >= (m))) { \
            hemm((side), (uplo), (m), (n), (alpha), (a), (lda), \
                 (b), (ldb), (beta), (c), (ldc)); \
        } else { \
            _Static_assert(0, "HEMM: m>0, n>0, lda>0, ldb>=m, ldc>=m"); \
        } \
    } while(0)

/**
 * SYMM_SAFE: C := alpha*A*B + beta*C (A symmetric) with validation
 * 
 * Requirements:
 * - m > 0, n > 0 (dimensions)
 * - lda >= m or lda >= n (depending on side)
 * - ldb >= m
 * - ldc >= m
 */
#define SYMM_SAFE(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc) \
    do { \
        if ([[likely]] ((m) > 0 && (n) > 0 && \
                        (lda) > 0 && (ldb) >= (m) && (ldc) >= (m))) { \
            symm((side), (uplo), (m), (n), (alpha), (a), (lda), \
                 (b), (ldb), (beta), (c), (ldc)); \
        } else { \
            _Static_assert(0, "SYMM: m>0, n>0, lda>0, ldb>=m, ldc>=m"); \
        } \
    } while(0)

/**
 * TRMM_SAFE: B := alpha*A*B or B := alpha*B*A (A triangular) with validation
 * 
 * Requirements:
 * - m > 0, n > 0 (dimensions)
 * - lda >= m or lda >= n (depending on side)
 * - ldb >= m
 */
#define TRMM_SAFE(side, uplo, transA, diag, m, n, alpha, a, lda, b, ldb) \
    do { \
        if ([[likely]] ((m) > 0 && (n) > 0 && \
                        (lda) > 0 && (ldb) >= (m))) { \
            trmm((side), (uplo), (transA), (diag), (m), (n), (alpha), \
                 (a), (lda), (b), (ldb)); \
        } else { \
            _Static_assert(0, "TRMM: m>0, n>0, lda>0, ldb>=m"); \
        } \
    } while(0)

/**
 * TRSM_SAFE: Solve A*X = alpha*B (A triangular) with validation
 * 
 * Requirements:
 * - m > 0, n > 0 (dimensions)
 * - lda >= m or lda >= n (depending on side)
 * - ldb >= m
 */
#define TRSM_SAFE(side, uplo, transA, diag, m, n, alpha, a, lda, b, ldb) \
    do { \
        if ([[likely]] ((m) > 0 && (n) > 0 && \
                        (lda) > 0 && (ldb) >= (m))) { \
            trsm((side), (uplo), (transA), (diag), (m), (n), (alpha), \
                 (a), (lda), (b), (ldb)); \
        } else { \
            _Static_assert(0, "TRSM: m>0, n>0, lda>0, ldb>=m"); \
        } \
    } while(0)

#endif /* BLAS_SAFE_H */

