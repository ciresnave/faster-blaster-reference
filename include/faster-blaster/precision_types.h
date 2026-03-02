/**
 * @file precision_types.h
 * @brief Precision type enumeration and constants for arbitrary precision support
 *
 * Defines precision types for BLAS operations supporting both IEEE 754 and
 * arbitrary precision (GMP/MPFR) implementations.
 *
 * Phase 0 Day 3: Precision Infrastructure Foundation
 */

#ifndef FB_PRECISION_TYPES_H
#define FB_PRECISION_TYPES_H

#include "fbr_export.h"

#include <stddef.h>
#include <stdint.h>

/* ============================================================================
 * PRECISION TYPE ENUMERATION
 * ============================================================================ */

/**
 * @enum fb_precision_t
 * @brief Enumeration of supported precision types for BLAS operations
 *
 * Each precision type corresponds to different underlying data types:
 * - FLOAT/DOUBLE: IEEE 754 single/double precision
 * - COMPLEX_FLOAT/COMPLEX_DOUBLE: Complex IEEE 754 types
 * - ARBITRARY: GMP/MPFR arbitrary precision (requires USE_GMP_MPFR)
 */
typedef enum {
    FB_PRECISION_FLOAT = 0,          /**< 32-bit IEEE 754 single precision */
    FB_PRECISION_DOUBLE = 1,         /**< 64-bit IEEE 754 double precision */
    FB_PRECISION_COMPLEX_FLOAT = 2,  /**< 32-bit complex (real + imag IEEE float) */
    FB_PRECISION_COMPLEX_DOUBLE = 3, /**< 64-bit complex (real + imag IEEE double) */
    FB_PRECISION_ARBITRARY = 4       /**< Arbitrary precision (requires USE_GMP_MPFR) */
} fb_precision_t;

/* ============================================================================
 * MPFR CONFIGURATION CONSTANTS
 * ============================================================================ */

#ifdef USE_GMP_MPFR

#include <gmp.h>
#include <mpfr.h>

/**
 * @def FB_MPFR_PREC_DEFAULT
 * @brief Default MPFR precision in bits
 *
 * 256 bits provides ~77 decimal digits of precision
 * Substantially higher than IEEE 754 double (53 bits ≈ 16 digits)
 */
#define FB_MPFR_PREC_DEFAULT 256

/**
 * @def FB_MPFR_PREC_EXTENDED
 * @brief Extended MPFR precision for high-precision calculations
 *
 * 1024 bits provides ~308 decimal digits of precision
 * Useful for ill-conditioned problems (e.g., Hilbert matrices)
 */
#define FB_MPFR_PREC_EXTENDED 1024

/**
 * @def FB_MPFR_PREC_MAXIMUM
 * @brief Maximum safe MPFR precision for Phase 0 Day 3
 *
 * Practical upper limit before performance severely degrades
 * Can be higher if memory available, but 4096 bits is reasonable ceiling
 */
#define FB_MPFR_PREC_MAXIMUM 4096

/**
 * @def FB_MPFR_ROUNDING_MODE
 * @brief Default MPFR rounding mode
 *
 * MPFR_RNDN = Round to nearest (IEEE 754 default)
 * Other options: MPFR_RNDZ (truncate), MPFR_RNDU (up), MPFR_RNDD (down)
 */
#define FB_MPFR_ROUNDING_MODE MPFR_RNDN

/**
 * @def FB_USE_GMP_MPFR
 * @brief Flag indicating GMP/MPFR libraries are available
 */
#define FB_USE_GMP_MPFR 1

#else

/* Disable MPFR precision type when USE_GMP_MPFR not defined */
#define FB_USE_GMP_MPFR 0

#endif /* USE_GMP_MPFR */

/* ============================================================================
 * PRECISION INFO STRUCTURE
 * ============================================================================ */

/**
 * @struct fb_precision_info_t
 * @brief Information about a precision type
 *
 * Metadata for each precision type including element size, whether it's
 * complex, and whether arbitrary precision support is available.
 */
typedef struct {
    fb_precision_t precision; /**< Precision type enumeration value */
    const char *name;         /**< Human-readable name ("float", "double", etc.) */
    size_t element_size;      /**< Size of single element in bytes */
    int is_complex;           /**< 1 if complex type, 0 if real */
    int is_arbitrary;         /**< 1 if arbitrary precision (MPFR-based) */
} fb_precision_info_t;

/* ============================================================================
 * PRECISION QUERY FUNCTIONS
 * ============================================================================ */

/**
 * @brief Get metadata about a precision type
 * @param[in] precision Precision type to query
 * @return Pointer to static precision_info structure, or NULL if invalid
 */
const fb_precision_info_t *fb_precision_get_info(fb_precision_t precision);

/**
 * @brief Check if precision type is available
 * @param[in] precision Precision type to check
 * @return 1 if available and compiled in, 0 otherwise
 *
 * Note: FB_PRECISION_ARBITRARY only available if compiled with USE_GMP_MPFR
 */
FBR_EXPORT int fb_precision_is_available(fb_precision_t precision);

/**
 * @brief Convert precision type to human-readable string
 * @param[in] precision Precision type
 * @return String name of precision type, or "unknown" if invalid
 */
const char *fb_precision_name(fb_precision_t precision);

/**
 * @brief Get element size in bytes for precision type
 * @param[in] precision Precision type
 * @return Number of bytes per element, or 0 if invalid
 */
FBR_EXPORT size_t fb_precision_element_size(fb_precision_t precision);

/**
 * @brief Check if precision type is complex
 * @param[in] precision Precision type
 * @return 1 if complex type (COMPLEX_FLOAT or COMPLEX_DOUBLE), 0 if real
 */
FBR_EXPORT int fb_precision_is_complex(fb_precision_t precision);

/**
 * @brief Check if precision type is arbitrary
 * @param[in] precision Precision type
 * @return 1 if arbitrary precision (requires MPFR), 0 if IEEE 754
 */
FBR_EXPORT int fb_precision_is_arbitrary(fb_precision_t precision);

/* ============================================================================
 * VALIDATION MACROS
 * ============================================================================ */

/**
 * @def FB_PRECISION_VALID(p)
 * @brief Check if precision value is in valid range
 */
#define FB_PRECISION_VALID(p) ((p) >= 0 && (p) <= 4)

/**
 * @def FB_PRECISION_IEEE754(p)
 * @brief Check if precision is IEEE 754 based (not arbitrary)
 */
#define FB_PRECISION_IEEE754(p) ((p) >= 0 && (p) <= 3)

#endif /* FB_PRECISION_TYPES_H */

