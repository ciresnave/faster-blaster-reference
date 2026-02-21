/**
 * @file precision_config.h
 * @brief Precision configuration and state management
 *
 * Phase 0 Day 3: Configuration structures for precision-aware operations
 */

#ifndef BLAS_REFERENCE_PRECISION_CONFIG_H
#define BLAS_REFERENCE_PRECISION_CONFIG_H

#include "precision_types.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @struct fb_precision_context_t
 * @brief Runtime context for precision-aware computation
 *
 * Manages active precision settings, error tracking, and temporary buffers
 */
typedef struct fb_precision_context_t {
    /** Current active precision */
    fb_precision_t current_precision;

    /** MPFR configuration for arbitrary precision */
    fb_precision_config_t mpfr_config;

    /** Track accumulated numerical error */
    double accumulated_error;

    /** Maximum error encountered in last operation */
    double max_error;

    /** Operation counter (for statistics) */
    uint64_t operation_count;

    /** Error counter (operations that exceeded tolerance) */
    uint64_t error_count;
} fb_precision_context_t;

/**
 * @brief Initialize global precision context
 *
 * Sets up default precision (PRECISION_DOUBLE), error tracking disabled,
 * and MPFR with 256-bit precision.
 *
 * @return Status code (0 = success)
 */
int fb_precision_context_init(void);

/**
 * @brief Get thread-local precision context
 *
 * Each thread has its own context to avoid synchronization overhead.
 *
 * @return Pointer to thread-local context
 */
fb_precision_context_t *fb_precision_context_get(void);

/**
 * @brief Set current active precision
 *
 * @param prec Target precision type
 * @return Previous precision (to restore later if needed)
 */
fb_precision_t fb_precision_set(fb_precision_t prec);

/**
 * @brief Get current active precision
 *
 * @return Current precision type
 */
fb_precision_t fb_precision_get(void);

/**
 * @brief Set MPFR configuration for arbitrary-precision operations
 *
 * @param config New configuration
 */
void fb_precision_set_config(const fb_precision_config_t *config);

/**
 * @brief Get current MPFR configuration
 *
 * @return Pointer to current configuration (do not modify)
 */
const fb_precision_config_t *fb_precision_get_config(void);

/**
 * @brief Reset error tracking statistics
 */
void fb_precision_reset_error_stats(void);

/**
 * @brief Get accumulated numerical error
 *
 * @return Total error accumulated across operations
 */
double fb_precision_get_accumulated_error(void);

/**
 * @brief Get maximum error observed
 *
 * @return Largest error in any single operation
 */
double fb_precision_get_max_error(void);

/**
 * @brief Get operation count
 *
 * @return Number of precision-aware operations executed
 */
uint64_t fb_precision_get_operation_count(void);

/**
 * @brief Print precision context statistics
 *
 * Useful for debugging and profiling precision characteristics
 */
void fb_precision_print_stats(void);

/**
 * @brief Enable/disable automatic error tracking
 *
 * Disabling improves performance when error bounds not needed
 *
 * @param enable 1 to enable, 0 to disable
 */
void fb_precision_set_error_tracking(int enable);

/**
 * @brief Check if error tracking is enabled
 *
 * @return 1 if enabled, 0 otherwise
 */
int fb_precision_get_error_tracking(void);

/**
 * @brief Cleanup precision context (MPFR memory, thread-local)
 */
void fb_precision_context_cleanup(void);

#ifdef __cplusplus
}
#endif

#endif // BLAS_REFERENCE_PRECISION_CONFIG_H

