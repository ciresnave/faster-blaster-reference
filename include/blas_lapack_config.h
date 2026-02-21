/**
 * @file blas_lapack_config.h
 * @brief Build-Time Configuration for BLAS/LAPACK Reference Implementation
 *
 * This header controls which features and operations are compiled
 * into the faster-blaster reference implementation.
 *
 * Configuration allows:
 * - Selective inclusion of operation families (BLAS L1/L2/L3, LAPACK categories)
 * - Precision level selection (standard, extended, quad-precision)
 * - Algorithm selection (compensated summation, FMA, iterative refinement)
 * - Optimization level control
 * - Feature detection and conditional compilation
 *
 * Usage:
 *   #include "blas_lapack_config.h"
 *   // All configuration is done, include feature headers
 *   #include "blas_quad_precision.h"
 *   #include "blas_compensated.h"
 */

#ifndef BLAS_LAPACK_CONFIG_H
#define BLAS_LAPACK_CONFIG_H

/* ====================================================================
   BLAS Level Selection
   ==================================================================== */

/**
 * Include BLAS Level 1 operations (56 operations)
 * AXPY, SCAL, COPY, SWAP, DOT, NRM2, ASUM, AMAX, ROTG, ROT, ROTM, etc.
 * Small vector operations
 */
#ifndef INCLUDE_BLAS_L1
#define INCLUDE_BLAS_L1 1
#endif

/**
 * Include BLAS Level 2 operations (90 operations)
 * GEMV, GER, SYMV, TRMV, TRSV, SBMV, SPMV, etc.
 * Matrix-vector operations
 */
#ifndef INCLUDE_BLAS_L2
#define INCLUDE_BLAS_L2 1
#endif

/**
 * Include BLAS Level 3 operations (30 operations)
 * GEMM, SYMM, TRMM, TRSM, SYRK, SYR2K, etc.
 * Matrix-matrix operations
 */
#ifndef INCLUDE_BLAS_L3
#define INCLUDE_BLAS_L3 1
#endif

/* ====================================================================
   LAPACK Category Selection
   ==================================================================== */

/**
 * Include LAPACK Driver Routines (251 operations)
 * GESV, POSV, GELS, GEEV, SYEV, GESVD, etc.
 * High-level problem solvers
 */
#ifndef INCLUDE_LAPACK_DRIVERS
#define INCLUDE_LAPACK_DRIVERS 1
#endif

/**
 * Include LAPACK Computational Routines (871 operations)
 * GETRF, POTRF, GEQRF, GEHRD, etc.
 * Lower-level factorizations and transformations
 */
#ifndef INCLUDE_LAPACK_COMPUTATIONAL
#define INCLUDE_LAPACK_COMPUTATIONAL 1
#endif

/**
 * Include LAPACK Auxiliary Routines (677 operations)
 * LARNM, LASCL, LANGE, LARF, etc.
 * Helper routines for LAPACK operations
 */
#ifndef INCLUDE_LAPACK_AUXILIARY
#define INCLUDE_LAPACK_AUXILIARY 1
#endif

/* ====================================================================
   Precision Mode Selection
   ==================================================================== */

/**
 * Use quad-precision (libquadmath __float128) for internal calculations
 * and verification. This provides ~34 decimal digits accuracy.
 *
 * When enabled:
 * - High-precision summation uses quad_dsum, quad_ddot
 * - Results returned in standard double precision with full precision
 * - Useful for generating reference values for comparison
 *
 * Default: 1 (enabled for reference implementation - better accuracy)
 * Set to 0 to disable on systems without libquadmath or when speed
 * is more important than maximum precision
 */
#ifndef USE_QUAD_PRECISION
#define USE_QUAD_PRECISION 1
#endif

/**
 * Use extended precision (long double) as fallback
 * when quad-precision is not available.
 *
 * Default: 1 (enabled - better than nothing)
 */
#ifndef USE_EXTENDED_PRECISION
#define USE_EXTENDED_PRECISION 1
#endif

/* ====================================================================
   Compensated Algorithm Selection
   ==================================================================== */

/**
 * Use Kahan summation for dot products and reductions
 * Provides +1-2 extra decimal digits of accuracy
 * Cost: ~2-3x overhead compared to naive summation
 *
 * Default: 1 (enabled - good accuracy/speed tradeoff)
 * Set to 0 to use naive summation (faster, less accurate)
 */
#ifndef USE_KAHAN_SUMMATION
#define USE_KAHAN_SUMMATION 1
#endif

/**
 * Use FMA (Fused Multiply-Add) for dot products and matrix operations
 * Provides +1 extra decimal digit of accuracy
 * Cost: 0 on modern CPUs with FMA support
 *
 * Default: Detected automatically (USE_FMA set by feature detection)
 * Set to 0 to disable FMA even if available
 */
#ifndef USE_FMA
#if defined(__FMA__) || defined(__AVX2__) || defined(__FMA3__) || defined(__ARM_NEON__) || defined(__wasm_simd128__)
#define USE_FMA 1
#else
#define USE_FMA 0
#endif
#endif

/**
 * Use iterative refinement for linear system solves
 * Improves solution accuracy for ill-conditioned systems
 * Cost: 2-3 additional solves per refinement step
 *
 * Default: 1 (enabled)
 */
#ifndef USE_ITERATIVE_REFINEMENT
#define USE_ITERATIVE_REFINEMENT 1
#endif

/* ====================================================================
   Floating-Point Behavior Control
   ==================================================================== */

/**
 * Enforce IEEE 754 strict behavior
 * - Disable fast-math optimizations (-fno-fast-math)
 * - Preserve signed zeros
 * - Handle NaN/Inf correctly
 * - Disable unsafe optimizations like (x - x) = 0
 *
 * This is essential for accurate BLAS/LAPACK implementations.
 * Compiler should be invoked with: -fno-fast-math
 */
#ifndef ENFORCE_IEEE754
#define ENFORCE_IEEE754 1
#endif

/**
 * Flush denormal numbers to zero for performance
 * Denormals have reduced precision but are rarely needed in BLAS/LAPACK
 *
 * Default: 0 (disabled - preserve denormals for accuracy)
 * Can be set to 1 on systems where denormal arithmetic is slow
 */
#ifndef FLUSH_DENORMALS
#define FLUSH_DENORMALS 0
#endif

/* ====================================================================
   Optimization Level Control
   ==================================================================== */

/**
 * Optimization level for reference implementation
 * Valid values: 0 (no optimization), 1 (basic), 2 (standard), 3 (aggressive)
 *
 * Affects:
 * - Loop unrolling depth
 * - Block size selection for BLAS Level 3
 * - Cache-oblivious algorithm choices
 *
 * Default: 2 (good balance of performance and accuracy)
 */
#ifndef OPTIMIZATION_LEVEL
#define OPTIMIZATION_LEVEL 2
#endif

/* ====================================================================
   Testing and Validation Configuration
   ==================================================================== */

/**
 * Generate additional diagnostic output for validation
 * Prints residual norms, condition number estimates, etc.
 *
 * Default: 0 (disabled)
 * Set to 1 for debugging or cross-validation
 */
#ifndef ENABLE_DIAGNOSTICS
#define ENABLE_DIAGNOSTICS 0
#endif

/**
 * Perform extra sanity checks on inputs and outputs
 * Verifies NaN/Inf handling, zero-sign preservation, etc.
 *
 * Default: 1 (enabled for reference implementation)
 * Can be disabled for production for minor speedup
 */
#ifndef ENABLE_SANITY_CHECKS
#define ENABLE_SANITY_CHECKS 1
#endif

/**
 * Compute and return condition number estimates with results
 * Tells user how ill-conditioned the problem is
 *
 * Default: 1 (enabled)
 */
#ifndef ENABLE_CONDITION_ESTIMATION
#define ENABLE_CONDITION_ESTIMATION 1
#endif

/* ====================================================================
   Feature Detection Macros (Set by compiler, not user)
   ==================================================================== */

/**
 * Detected at compile time: Does compiler support __float128?
 * Requires GCC or Clang with -fquadmath
 */
#if defined(__GNUC__) || defined(__clang__)
#define HAS_FLOAT128 1
#else
#define HAS_FLOAT128 0
#endif

/**
 * Detected at compile time: Does CPU support FMA?
 * More conservative than USE_FMA (which can be disabled by user)
 */
#if USE_FMA
#define HAS_FMA_SUPPORT 1
#else
#define HAS_FMA_SUPPORT 0
#endif

/**
 * Detected at compile time: C standard version
 */
#if defined(__STDC_VERSION__)
#if __STDC_VERSION__ >= 202311L
#define C_STANDARD_2023 1
#elif __STDC_VERSION__ >= 201710L
#define C_STANDARD_2018 1
#elif __STDC_VERSION__ >= 201112L
#define C_STANDARD_2011 1
#else
#define C_STANDARD_1999 1
#endif
#endif

/* ====================================================================
   Conditional Compilation Macros
   ==================================================================== */

/**
 * Compile BLAS Level 1 if enabled
 */
#if INCLUDE_BLAS_L1
#define COMPILE_BLAS_L1(code) code
#else
#define COMPILE_BLAS_L1(code) /* disabled */
#endif

/**
 * Compile BLAS Level 2 if enabled
 */
#if INCLUDE_BLAS_L2
#define COMPILE_BLAS_L2(code) code
#else
#define COMPILE_BLAS_L2(code) /* disabled */
#endif

/**
 * Compile BLAS Level 3 if enabled
 */
#if INCLUDE_BLAS_L3
#define COMPILE_BLAS_L3(code) code
#else
#define COMPILE_BLAS_L3(code) /* disabled */
#endif

/**
 * Compile LAPACK drivers if enabled
 */
#if INCLUDE_LAPACK_DRIVERS
#define COMPILE_LAPACK_DRIVERS(code) code
#else
#define COMPILE_LAPACK_DRIVERS(code) /* disabled */
#endif

/**
 * Compile LAPACK computational if enabled
 */
#if INCLUDE_LAPACK_COMPUTATIONAL
#define COMPILE_LAPACK_COMPUTATIONAL(code) code
#else
#define COMPILE_LAPACK_COMPUTATIONAL(code) /* disabled */
#endif

/**
 * Compile LAPACK auxiliary if enabled
 */
#if INCLUDE_LAPACK_AUXILIARY
#define COMPILE_LAPACK_AUXILIARY(code) code
#else
#define COMPILE_LAPACK_AUXILIARY(code) /* disabled */
#endif

/* ====================================================================
   Precision Tier Selection Macros
   ==================================================================== */

/**
 * Select computation precision based on configuration
 * Used internally by BLAS/LAPACK routines
 */
#if USE_QUAD_PRECISION && HAS_FLOAT128
#define COMPUTE_PRECISION quad /* __float128 */
#elif USE_EXTENDED_PRECISION && defined(__SIZEOF_LONG_DOUBLE__)
#define COMPUTE_PRECISION ld /* long double */
#else
#define COMPUTE_PRECISION double /* Standard double */
#endif

#endif /* BLAS_LAPACK_CONFIG_H */

