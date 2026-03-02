/**
 * @file blas_attributes.h
 * @brief C23 Function Attributes for Optimization Hints
 *
 * Provides portable, compiler-friendly attributes for:
 * - Function purity (helps with CSE, DCE, loop optimizations)
 * - Memory qualification (restrict, aligned)
 * - Compiler optimization directives
 * - Branch prediction hints
 *
 * All attributes are optional (can be compiled away) but provide significant
 * performance benefits when used correctly.
 */

#ifndef BLAS_ATTRIBUTES_H
#define BLAS_ATTRIBUTES_H

/* FBR_EXPORT: __declspec(dllexport/dllimport) on Windows, visibility on ELF.
 * Included here so files that include only blas_attributes.h still get it. */
#include "fbr_export.h"

/* ============================================================================
   Function Purity Attributes
   ============================================================================ */

/**
 * BLAS_PURE: Function has no side effects and result depends only on parameters
 *
 * Allows:
 * - Common subexpression elimination (CSE)
 * - Dead code elimination (DCE)
 * - Loop hoisting
 * - Memoization
 *
 * Safe for: All kernels that only read from inputs and produce output
 * Warning: Ensure function doesn't access global state or perform I/O
 */
#define BLAS_PURE [[gnu::pure]]

/**
 * BLAS_CONST: Stronger than pure - function result depends only on numeric values
 *
 * Like PURE but also allows across memory barriers.
 * Use when function result is truly deterministic based only on arguments.
 *
 * Safe for: Mathematical functions (magnitude, conjugate, etc.)
 */
#define BLAS_CONST [[gnu::const]]

/**
 * BLAS_NOSIDE: Mark functions with no side effects (alias for PURE)
 */
#define BLAS_NOSIDE [[gnu::pure]]

/* ============================================================================
   Memory Qualification Attributes
   ============================================================================ */

/**
 * BLAS_RESTRICT: Explicitly mark pointers as non-aliasing (C23)
 *
 * Tells compiler that this pointer doesn't alias with other pointers in scope.
 * Enables aggressive optimizations:
 * - Load/store reordering
 * - Loop vectorization
 * - SIMD transformations
 *
 * Use on: All matrix pointers in GEMM, TRMM, SYMM, etc.
 */
#define BLAS_RESTRICT restrict

/**
 * BLAS_ALIGNED_32: Guarantee 32-byte alignment (for SSE/AVX)
 *
 * Aligns data for efficient SIMD operations.
 * 32 bytes = 8x float32 or 4x float64
 */
#define BLAS_ALIGNED_32 [[gnu::aligned(32)]]

/**
 * BLAS_ALIGNED_64: Guarantee 64-byte alignment (for AVX-512)
 *
 * Aligns data for AVX-512 operations.
 * 64 bytes = 16x float32 or 8x float64
 */
#define BLAS_ALIGNED_64 [[gnu::aligned(64)]]

/* ============================================================================
   Loop & Branch Optimization Attributes
   ============================================================================ */

/**
 * BLAS_LIKELY: Compiler hint - this branch is likely taken
 *
 * Use in: Error checking, common case optimization
 * Example:
 *   if ([[likely]] (n > 0)) {
 *       // Main computation path
 *   } else {
 *       // Rare error case
 *   }
 */
#define BLAS_LIKELY [[likely]]

/**
 * BLAS_UNLIKELY: Compiler hint - this branch is unlikely
 *
 * Use in: Error handling, rare cases
 * Example:
 *   if ([[unlikely]] (n <= 0)) {
 *       return;  // Rare case - return early
 *   }
 */
#define BLAS_UNLIKELY [[unlikely]]

/**
 * BLAS_FLATTEN: Force function inlining in specific contexts
 *
 * Tells compiler to prefer inlining this function.
 * Useful for small helper functions in tight loops.
 */
#define BLAS_FLATTEN [[gnu::flatten]]

/**
 * BLAS_ALWAYS_INLINE: Force aggressive inlining
 *
 * Use for: Very small helper functions (cmul, magnitude, etc.)
 * Warning: Can increase code size - use judiciously
 */
#define BLAS_ALWAYS_INLINE [[gnu::always_inline]] inline

/**
 * BLAS_NO_INLINE: Prevent inlining of function
 *
 * Use for: Large functions where inlining would hurt code size
 */
#define BLAS_NO_INLINE [[gnu::noinline]]

/* ============================================================================
   Combined Decorators for Common Patterns
   ============================================================================ */

/**
 * BLAS_L1_KERNEL: Decorator for BLAS Level 1 kernels
 *
 * Applied to: AXPY, SCAL, COPY, DOT, NRM2, ASUM, SWAP
 *
 * Includes:
 * - [[gnu::always_inline]] - small kernels should be inlined
 */
#define BLAS_L1_KERNEL [[gnu::always_inline]]

/**
 * BLAS_L2_KERNEL: Decorator for BLAS Level 2 kernels
 *
 * Applied to: GEMV, HEMV, SYMV, TRMV, TRSV
 *
 * Includes:
 * - [[gnu::nothrow]] - function won't throw
 * - No always_inline (medium-size functions)
 */
#define BLAS_L2_KERNEL [[gnu::nothrow]]

/**
 * BLAS_L3_KERNEL: Decorator for BLAS Level 3 kernels
 *
 * Applied to: GEMM, HEMM, SYMM, TRMM, TRSM
 *
 * Includes:
 * - [[gnu::nothrow]] - function won't throw
 * - optimize("align-loops=32") for loop alignment
 */
#define BLAS_L3_KERNEL [[gnu::nothrow]]

/**
 * BLAS_LAPACK_DRIVER: Decorator for LAPACK driver routines
 *
 * Applied to: GESV, GEEV, GESVD, QR, LU, etc.
 *
 * Includes:
 * - [[gnu::nothrow]] - doesn't throw
 * - Note: Not marked PURE because drivers modify output arrays
 */
#define BLAS_LAPACK_DRIVER [[gnu::nothrow]]

/* ============================================================================
   Performance Hints (GCC/Clang specific but portable)
   ============================================================================ */

/**
 * BLAS_HOT: Mark function as "hot" (called frequently in tight loops)
 *
 * Compiler allocates more optimization budget to this function.
 * Useful for: Level 1 kernels, GEMM micro-kernels
 */
#define BLAS_HOT [[gnu::hot]]

/**
 * BLAS_COLD: Mark function as "cold" (rarely called)
 *
 * Compiler optimizes for size, not speed.
 * Useful for: Error handling functions, edge case handlers
 */
#define BLAS_COLD [[gnu::cold]]

/**
 * BLAS_SECTION: Place function in specific code section
 *
 * Example:
 *   BLAS_SECTION(".text.hot.gemm")
 *   void sgemm_ref(...)
 *
 * Helps with: CPU cache utilization, locality of reference
 */
#define BLAS_SECTION(section) [[gnu::section(section)]]

/* ============================================================================
   Assertion Helpers
   ============================================================================ */

/**
 * BLAS_ASSERT_DIMENSION: Compile-time dimension checking
 *
 * Example:
 *   BLAS_ASSERT_DIMENSION(m > 0, "Matrix dimension M must be positive");
 */
#define BLAS_ASSERT_DIMENSION(cond, msg) _Static_assert((cond), msg)

/**
 * BLAS_LIKELY_EQ: Branch hint when values are likely equal
 */
#define BLAS_LIKELY_EQ(a, b) ([[likely]] ((a) == (b)))

/**
 * BLAS_UNLIKELY_EQ: Branch hint when values are unlikely equal
 */
#define BLAS_UNLIKELY_EQ(a, b) ([[unlikely]] ((a) == (b)))

/* ============================================================================
   LAPACK Decorators
   ============================================================================ */

/**
 * LAPACK_KERNEL: Decorator for LAPACK computational routines
 *
 * Applied to: All 824 computational operations (QR, LU, eigenvalues, SVD, etc.)
 *
 * Includes:
 * - [[gnu::nothrow]] - function won't throw exceptions
 *
 * Note: LAPACK routines are not marked as pure/const because they:
 * - May modify workspace and output arrays
 * - Perform pivoting operations with side effects
 * - Update info parameters to report success/failure
 */
#define LAPACK_KERNEL [[gnu::nothrow]]

/**
 * LAPACK_AUX: Decorator for LAPACK auxiliary routines
 *
 * Applied to: All 791 auxiliary operations (scaling, copying, utility functions)
 *
 * Includes:
 * - [[gnu::nothrow]] - function won't throw exceptions
 *
 * Auxiliary routines are lower-level utilities that support computational routines.
 */
#define LAPACK_AUX [[gnu::nothrow]]

#endif /* BLAS_ATTRIBUTES_H */

