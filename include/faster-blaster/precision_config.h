/**
 * @file precision_config.h
 * @brief Configuration structures for arbitrary precision operations
 *
 * Defines configuration structures and callbacks for managing precision
 * settings across BLAS operations.
 *
 * Phase 0 Day 3: Precision Infrastructure Foundation
 */

#ifndef FB_PRECISION_CONFIG_H
#define FB_PRECISION_CONFIG_H

#include "fbr_export.h"

#include "precision_types.h"

#ifdef USE_GMP_MPFR
#include <mpfr.h>
#endif

/* ============================================================================
 * MPFR CONFIGURATION STRUCTURE
 * ============================================================================ */

/**
 * @struct fb_mpfr_config_t
 * @brief Configuration for arbitrary precision (MPFR) operations
 *
 * Encapsulates all configuration needed for a sequence of MPFR operations,
 * including precision in bits and rounding mode.
 */
typedef struct {
#ifdef USE_GMP_MPFR
    mpfr_prec_t precision;    /**< Precision in bits (default: FB_MPFR_PREC_DEFAULT) */
    mpfr_rnd_t rounding_mode; /**< Rounding mode (default: MPFR_RNDN) */
#else
    unsigned long precision; /**< Precision value (ignored if no MPFR) */
    int rounding_mode;       /**< Rounding mode value (ignored if no MPFR) */
#endif
} fb_mpfr_config_t;

/* ============================================================================
 * OPERATION CONFIGURATION STRUCTURE
 * ============================================================================ */

/**
 * @struct fb_operation_config_t
 * @brief Configuration for a precision-independent operation
 *
 * Combines IEEE 754 and arbitrary precision settings, allowing per-operation
 * customization of behavior.
 */
typedef struct {
    fb_precision_t precision;     /**< Target precision type */
    fb_mpfr_config_t mpfr_config; /**< MPFR-specific settings (if arbitrary) */
} fb_operation_config_t;

/* ============================================================================
 * CONFIGURATION INITIALIZATION
 * ============================================================================ */

/**
 * @brief Create default MPFR configuration
 * @return fb_mpfr_config_t with default values:
 *   - precision: FB_MPFR_PREC_DEFAULT (256 bits)
 *   - rounding_mode: FB_MPFR_ROUNDING_MODE (MPFR_RNDN)
 *
 * Note: Safe to call even if USE_GMP_MPFR not defined (returns dummy config)
 */
FBR_EXPORT fb_mpfr_config_t fb_mpfr_config_default(void);

/**
 * @brief Create custom MPFR configuration
 * @param[in] precision Desired precision in bits (recommended: 256, 1024, or 4096)
 * @param[in] rounding_mode Desired rounding mode (e.g., MPFR_RNDN)
 * @return fb_mpfr_config_t with specified values
 *
 * Note: If USE_GMP_MPFR not defined, returns dummy config (ignored by dispatcher)
 */
FBR_EXPORT fb_mpfr_config_t fb_mpfr_config_custom(unsigned long precision, int rounding_mode);

/**
 * @brief Create a high-precision MPFR configuration
 * @return fb_mpfr_config_t with extended precision defaults
 */
FBR_EXPORT fb_mpfr_config_t fb_mpfr_config_high(void);

/**
 * @brief Create default operation configuration
 * @param[in] precision Target precision type
 * @return fb_operation_config_t with default MPFR settings
 */
FBR_EXPORT fb_operation_config_t fb_operation_config_default(fb_precision_t precision);

/**
 * @brief Create custom operation configuration
 * @param[in] precision Target precision type
 * @param[in] mpfr_precision MPFR precision in bits (ignored if not arbitrary)
 * @return fb_operation_config_t with specified settings
 */
FBR_EXPORT fb_operation_config_t fb_operation_config_custom(fb_precision_t precision, unsigned long mpfr_precision);

/* ============================================================================
 * CONFIGURATION VALIDATION
 * ============================================================================ */

/**
 * @brief Validate MPFR configuration
 * @param[in] config MPFR configuration to validate
 * @return 1 if valid, 0 otherwise
 *
 * Checks precision is within valid range and rounding mode is recognized
 */
FBR_EXPORT int fb_mpfr_config_validate(const fb_mpfr_config_t *config);

/**
 * @brief Validate operation configuration
 * @param[in] config Operation configuration to validate
 * @return 1 if valid, 0 otherwise
 *
 * Checks precision type exists and MPFR config is valid (if applicable)
 */
FBR_EXPORT int fb_operation_config_validate(const fb_operation_config_t *config);

/* ============================================================================
 * CONFIGURATION PRESETS
 * ============================================================================ */

/**
 * @struct fb_precision_preset_t
 * @brief Predefined precision configurations for common use cases
 */
typedef struct {
    const char *name;             /**< Preset name (e.g., "IEEE754", "EXTENDED", "MAXIMUM") */
    fb_operation_config_t config; /**< Configuration for this preset */
} fb_precision_preset_t;

/**
 * @brief Get standard precision preset by name
 * @param[in] preset_name Preset name ("IEEE754", "EXTENDED", "MAXIMUM")
 * @return fb_operation_config_t for named preset, or default if name invalid
 *
 * Presets:
 * - "IEEE754": FB_PRECISION_DOUBLE (53 bits effective)
 * - "EXTENDED": FB_PRECISION_ARBITRARY with 1024 bits (for Phase 0 Day 3)
 * - "MAXIMUM": FB_PRECISION_ARBITRARY with FB_MPFR_PREC_MAXIMUM bits
 */
FBR_EXPORT fb_operation_config_t fb_precision_get_preset(const char *preset_name);

/**
 * @brief List all available presets
 * @param[out] presets Array to fill with available presets (caller allocated)
 * @param[in] max_count Maximum number of presets to return
 * @return Number of presets filled into array
 *
 * Use case: Discovery of available precision configurations
 */
FBR_EXPORT int fb_precision_list_presets(fb_precision_preset_t *presets, int max_count);

#endif /* FB_PRECISION_CONFIG_H */

