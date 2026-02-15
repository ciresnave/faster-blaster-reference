/**
 * @file precision_types.h
 * @brief Precision type enumeration and constants for arbitrary-precision arithmetic
 *
 * Phase 0 Day 3: Foundation for precision infrastructure
 * Defines precision types (float, double, complex, arbitrary-precision)
 * and constants for MPFR configuration.
 */

#ifndef BLAS_REFERENCE_PRECISION_TYPES_H
#define BLAS_REFERENCE_PRECISION_TYPES_H

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

/* Optional GMP/MPFR support */
#ifdef USE_GMP_MPFR
#include <gmp.h>
#include <mpfr.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @enum fb_precision_t
 * @brief Supported precision types in faster-blaster
 */
typedef enum {
    PRECISION_FLOAT = 0,          /**< IEEE 754 single-precision (float) */
    PRECISION_DOUBLE = 1,         /**< IEEE 754 double-precision (double) */
    PRECISION_COMPLEX_FLOAT = 2,  /**< Complex single-precision (float complex) */
    PRECISION_COMPLEX_DOUBLE = 3, /**< Complex double-precision (double complex) */
    PRECISION_ARBITRARY = 4       /**< Arbitrary precision (MPFR-based) */
} fb_precision_t;

/**
 * @brief Get size of a single element in bytes for a given precision
 *
 * @param prec Precision type
 * @return Size in bytes (4 for float, 8 for double, etc.)
 */
size_t fb_precision_size(fb_precision_t prec);

/**
 * @brief Get human-readable string for precision type
 *
 * @param prec Precision type
 * @return Static string (e.g., "float", "double", "arbitrary")
 */
const char *fb_precision_name(fb_precision_t prec);

/**
 * @brief Check if precision is a complex type
 *
 * @param prec Precision type
 * @return 1 if complex, 0 if real
 */
int fb_precision_is_complex(fb_precision_t prec);

/**
 * @brief Get base precision for complex types
 *
 * @param prec Precision type (may be complex or real)
 * @return Base precision: PRECISION_FLOAT or PRECISION_DOUBLE
 */
fb_precision_t fb_precision_base(fb_precision_t prec);

/**
 * @struct fb_precision_config_t
 * @brief Configuration for arbitrary-precision (MPFR) operations
 *
 * These settings control how MPFR computations are performed.
 * Default values are set via fb_precision_config_default().
 */
#ifdef USE_GMP_MPFR
typedef struct {
    /** Bit precision (53 ≈ IEEE double, 150+ for high precision) */
    mpfr_prec_t bit_precision;

    /** MPFR rounding mode (MPFR_RNDN = round-to-nearest) */
    mpfr_rnd_t rounding_mode;

    /** Enable error tracking (stores ULP error in output) */
    int track_error;

    /** Maximum iterations for iterative algorithms (Krylov, Newton) */
    int max_iterations;

    /** Convergence tolerance (relative accuracy needed) */
    double tolerance;

    /** Pre-allocate temporary buffers for performance */
    int preallocate_temps;

    /** Size of pre-allocated temporary pool (count of mpfr_t objects) */
    int temp_pool_size;
} fb_precision_config_t;
#else
/* Stub for when GMP/MPFR not available */
typedef struct {
    int dummy; /* Placeholder */
} fb_precision_config_t;
#endif

/**
 * @brief Get default MPFR configuration for current precision
 *
 * Default: 256 bits precision, MPFR_RNDN (round to nearest)
 *
 * @return Initialized config struct
 */
fb_precision_config_t fb_precision_config_default(void);

/**
 * @brief Get high-precision MPFR configuration (rigorous error bounds)
 *
 * High-precision: 512 bits, MPFR_RNDZ (round towards zero)
 * Used when maximum accuracy is required (e.g., numerical validation)
 *
 * @return Initialized high-precision config
 */
fb_precision_config_t fb_precision_config_high(void);

/**
 * @brief MPFR Default Precision Constants
 */
#define FB_PRECISION_DEFAULT_BITS 256     /**< Default: 256 bits ≈ 77 decimal digits */
#define FB_PRECISION_DOUBLE_EQUIV 53      /**< Matches IEEE double: 53 bits ≈ 15-17 decimal */
#define FB_PRECISION_HIGH_BITS 512        /**< High precision: 512 bits ≈ 154 decimal digits */
#define FB_PRECISION_ULTRA_HIGH_BITS 1024 /**< Ultra-high: 1024 bits ≈ 308 decimal digits */

/**
 * @brief MPFR Rounding Mode Wrappers
 *
 * Simplify rounding mode usage (mpfr.h defines MPFR_RNDN, etc.)
 */
#define FB_ROUNDING_NEAREST 0        /**< Round to nearest (banker's rounding) */
#define FB_ROUNDING_TOWARDS_ZERO 1   /**< Round towards zero (truncation) */
#define FB_ROUNDING_UP 2             /**< Round towards +∞ */
#define FB_ROUNDING_DOWN 3           /**< Round towards -∞ */
#define FB_ROUNDING_AWAY_FROM_ZERO 4 /**< Round away from zero */

/**
 * @brief Machine Epsilon for Standard Precisions
 *
 * These are IEEE 754 constants for reference:
 * - FLT_EPSILON ≈ 1.19e-7 (float)
 * - DBL_EPSILON ≈ 2.22e-16 (double)
 */
#define FB_EPSILON_FLOAT 1.192092896e-07f
#define FB_EPSILON_DOUBLE 2.220446049250313e-16

/**
 * @brief Minimum/Maximum Finite Values
 */
#define FB_FLT_MAX 3.402823466e+38f
#define FB_FLT_MIN 1.175494351e-38f
#define FB_DBL_MAX 1.7976931348623157e+308
#define FB_DBL_MIN 2.2250738585072014e-308

#ifdef __cplusplus
}
#endif

#endif // BLAS_REFERENCE_PRECISION_TYPES_H
