/**
 * @file precision_dispatch.h
 * @brief Dispatcher functions for routing to precision-appropriate implementations
 *
 * Provides runtime selection between IEEE 754 and arbitrary precision (MPFR)
 * implementations based on precision type parameter.
 *
 * Phase 0 Day 3: Precision Infrastructure Foundation
 */

#ifndef FB_PRECISION_DISPATCH_H
#define FB_PRECISION_DISPATCH_H

#include "fbr_export.h"

#include "precision_config.h"
#include "precision_types.h"


/* ============================================================================
 * STATUS CODES
 * ============================================================================ */

/**
 * @enum fb_blas_status_t
 * @brief Return status for BLAS operations
 */
typedef enum {
    FB_SUCCESS = 0,                  /**< Operation completed successfully */
    FB_ERROR_INVALID_PRECISION = -1, /**< Invalid precision type specified */
    FB_ERROR_NOT_AVAILABLE = -2,     /**< Precision not compiled/available */
    FB_ERROR_INVALID_ARGS = -3,      /**< Invalid arguments (NULL pointers, bad sizes) */
    FB_ERROR_MEMORY = -4,            /**< Memory allocation failed */
    FB_ERROR_MPFR = -5               /**< MPFR operation failed */
} fb_blas_status_t;

/* ============================================================================
 * DISPATCHER INFRASTRUCTURE
 * ============================================================================ */

/**
 * @brief Initialize precision dispatch infrastructure
 * @return FB_SUCCESS on success, error code otherwise
 *
 * Called once at library initialization. Sets up function tables and
 * validates GMP/MPFR availability.
 */
FBR_EXPORT fb_blas_status_t fb_precision_init(void);

/**
 * @brief Cleanup precision dispatch infrastructure
 * @return FB_SUCCESS on success, error code otherwise
 *
 * Called at library shutdown. Frees internal resources.
 */
FBR_EXPORT fb_blas_status_t fb_precision_cleanup(void);

/**
 * @brief Check if precision dispatch is initialized
 * @return 1 if initialized, 0 otherwise
 */
FBR_EXPORT int fb_precision_is_initialized(void);

/* ============================================================================
 * CAPABILITY QUERIES
 * ============================================================================ */

/**
 * @brief Query maximum supported precision
 * @return Maximum precision in bits, or 64 (IEEE 754 double) if MPFR unavailable
 *
 * Useful for determining realistic precision limits at runtime
 */
unsigned long fb_precision_max_bits(void);

/**
 * @brief Query MPFR library version
 * @param[out] major Version major component (NULL acceptable)
 * @param[out] minor Version minor component (NULL acceptable)
 * @param[out] patch Version patch component (NULL acceptable)
 *
 * Note: Returns 0,0,0 if USE_GMP_MPFR not defined
 */
FBR_EXPORT void fb_mpfr_version(int *major, int *minor, int *patch);

/**
 * @brief Query GMP library version
 * @param[out] major Version major component (NULL acceptable)
 * @param[out] minor Version minor component (NULL acceptable)
 * @param[out] patch Version patch component (NULL acceptable)
 *
 * Note: Returns 0,0,0 if USE_GMP_MPFR not defined
 */
FBR_EXPORT void fb_gmp_version(int *major, int *minor, int *patch);

/* ============================================================================
 * ERROR HANDLING
 * ============================================================================ */

/**
 * @brief Convert status code to human-readable message
 * @param[in] status Status code from BLAS operation
 * @return String describing the status, never NULL
 */
const char *fb_blas_status_message(fb_blas_status_t status);

/**
 * @brief Set error handler callback
 * @param[in] handler Function to call on errors (NULL to disable)
 *
 * Error handler signature: void (*handler)(fb_blas_status_t status, const char *msg)
 * Called after every operation that returns non-success status
 *
 * Default: No error handler (silent failures, check return status)
 */
typedef void (*fb_error_handler_t)(fb_blas_status_t status, const char *msg);
FBR_EXPORT void fb_precision_set_error_handler(fb_error_handler_t handler);

/* ============================================================================
 * PRECISION-AWARE MEMORY MANAGEMENT (for MPFR arrays)
 * ============================================================================ */

/**
 * @brief Allocate array of MPFR variables
 * @param[in] count Number of MPFR variables to allocate
 * @param[in] precision Precision in bits
 * @return Pointer to allocated array, or NULL on failure
 *
 * Allocates contiguous array of mpfr_t structures and initializes each.
 * Only meaningful if USE_GMP_MPFR defined.
 */
void *fb_mpfr_array_alloc(size_t count, unsigned long precision);

/**
 * @brief Free array of MPFR variables
 * @param[in] array Previously allocated by fb_mpfr_array_alloc
 * @param[in] count Number of elements in array
 *
 * Clears all MPFR variables and frees memory.
 * Safe to call with NULL array.
 */
FBR_EXPORT void fb_mpfr_array_free(void *array, size_t count);

/**
 * @brief Convert IEEE 754 array to MPFR array
 * @param[in] src_ieee754 Source IEEE 754 array (floats or doubles)
 * @param[in] count Number of elements
 * @param[in] src_precision Source precision type (FB_PRECISION_FLOAT or FB_PRECISION_DOUBLE)
 * @param[out] dst_mpfr Destination MPFR array
 * @param[in] dst_precision Target MPFR precision in bits
 * @return FB_SUCCESS on success, error code otherwise
 *
 * Converts IEEE 754 values to MPFR with specified precision.
 * Useful for setup: initialize with IEEE, then convert to MPFR.
 */
FBR_EXPORT fb_blas_status_t fb_mpfr_convert_from_ieee754(const void *src_ieee754, size_t count, fb_precision_t src_precision,
                                              void *dst_mpfr, unsigned long dst_precision);

/**
 * @brief Convert MPFR array to IEEE 754 array
 * @param[in] src_mpfr Source MPFR array
 * @param[in] count Number of elements
 * @param[out] dst_ieee754 Destination IEEE 754 array
 * @param[in] dst_precision Target precision type (FB_PRECISION_FLOAT or FB_PRECISION_DOUBLE)
 * @return FB_SUCCESS on success, error code otherwise
 *
 * Converts MPFR values to IEEE 754 with specified precision.
 * Useful for output: compute with MPFR, then convert to IEEE for display.
 */
FBR_EXPORT fb_blas_status_t fb_mpfr_convert_to_ieee754(const void *src_mpfr, size_t count, void *dst_ieee754,
                                            fb_precision_t dst_precision);

/* ============================================================================
 * COMPARISON & DEBUGGING
 * ============================================================================ */

/**
 * @brief Compare IEEE 754 vs MPFR computation results
 * @param[in] ieee754_result Result from IEEE 754 computation
 * @param[in] mpfr_result Result from MPFR computation
 * @param[in] mpfr_precision Precision used for MPFR computation
 * @param[out] ulp_difference ULP (units in last place) difference (NULL acceptable)
 * @return Absolute difference between results
 *
 * Useful for demonstrating precision improvement.
 * Example: 0.1 + 0.2 should differ by ~5.55e-17 in IEEE 754 vs 0.0 in MPFR
 */
FBR_EXPORT double fb_precision_compare(double ieee754_result, const void *mpfr_result, unsigned long mpfr_precision,
                            unsigned long *ulp_difference);

/**
 * @brief Enable/disable debug logging
 * @param[in] enable 1 to enable debug output, 0 to disable
 *
 * When enabled, prints details about dispatcher decisions, MPFR operations,
 * conversions, etc. to stderr.
 */
FBR_EXPORT void fb_precision_debug_enable(int enable);

#endif /* FB_PRECISION_DISPATCH_H */

