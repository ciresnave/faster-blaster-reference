/**
 * @file precision_config.c
 * @brief Implementation of precision configuration functions
 *
 * Phase 0 Day 3: Precision Infrastructure Implementation
 */

#include "fbr_export.h"
#include "faster-blaster/precision_config.h"
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * MPFR CONFIGURATION INITIALIZATION
 * ============================================================================ */

FBR_EXPORT fb_mpfr_config_t fb_mpfr_config_default(void) {
    fb_mpfr_config_t config;

#ifdef USE_GMP_MPFR
    config.precision = FB_MPFR_PREC_DEFAULT; /* 256 bits */
    config.rounding_mode = MPFR_RNDN;        /* Round to nearest */
#else
    config.precision = 256;
    config.rounding_mode = 0;
#endif

    return config;
}

FBR_EXPORT fb_mpfr_config_t fb_mpfr_config_custom(unsigned long precision, int rounding_mode) {
    fb_mpfr_config_t config;

#ifdef USE_GMP_MPFR
    /* Clamp precision to reasonable bounds */
    if (precision < 53) {
        precision = 53; /* At least IEEE 754 double */
    } else if (precision > FB_MPFR_PREC_MAXIMUM) {
        precision = FB_MPFR_PREC_MAXIMUM;
    }

    config.precision = precision;
    config.rounding_mode = rounding_mode;
#else
    config.precision = precision;
    config.rounding_mode = rounding_mode;
#endif

    return config;
}

/* ============================================================================
 * HIGH PRECISION CONFIGURATION (Common use case)
 * ============================================================================ */

FBR_EXPORT fb_mpfr_config_t fb_mpfr_config_high(void) {
    /* Use extended precision (1024 bits) for ill-conditioned problems */
#ifdef USE_GMP_MPFR
    return fb_mpfr_config_custom(1024, 0); /* FB_MPFR_PREC_EXTENDED */
#else
    return fb_mpfr_config_custom(1024, 0);
#endif
}

/* ============================================================================
 * OPERATION CONFIGURATION FUNCTIONS (STUBS for Phase 0 Day 3)
 * ============================================================================ */

FBR_EXPORT fb_operation_config_t fb_operation_config_default(fb_precision_t precision) {
    fb_operation_config_t config;
    config.precision = precision;
    config.mpfr_config = fb_mpfr_config_default();
    return config;
}

FBR_EXPORT fb_operation_config_t fb_operation_config_custom(fb_precision_t precision, unsigned long mpfr_precision) {
    fb_operation_config_t config;
    config.precision = precision;
    config.mpfr_config = fb_mpfr_config_custom(mpfr_precision, 0);
    return config;
}

/* ============================================================================
 * VALIDATION FUNCTIONS (STUBS for Phase 0 Day 3)
 * ============================================================================ */

FBR_EXPORT int fb_mpfr_config_validate(const fb_mpfr_config_t *config) {
    if (!config)
        return 0;
    /* Basic validation: precision should be reasonable (53-4096 bits) */
    return (config->precision >= 53);
}

FBR_EXPORT int fb_operation_config_validate(const fb_operation_config_t *config) {
    if (!config)
        return 0;
    /* Validate precision type is valid and MPFR config if applicable */
    if (config->precision < 0 || config->precision > 4) {
        return 0; /* Invalid precision type enum */
    }
    return fb_mpfr_config_validate(&config->mpfr_config);
}

/* ============================================================================
 * PRESET FUNCTIONS (STUBS for Phase 0 Day 3)
 * ============================================================================ */

FBR_EXPORT fb_operation_config_t fb_precision_get_preset(const char *preset_name) {
    fb_operation_config_t config = fb_operation_config_default(0);

    if (!preset_name) {
        return config;
    }

    if (strcmp(preset_name, "EXTENDED") == 0) {
        /* EXTENDED: Arbitrary precision with 1024 bits */
#ifdef USE_GMP_MPFR
        config.precision = 4; /* FB_PRECISION_ARBITRARY */
        config.mpfr_config = fb_mpfr_config_custom(1024, 0);
#endif
    } else if (strcmp(preset_name, "MAXIMUM") == 0) {
        /* MAXIMUM: Arbitrary precision with 4096 bits */
#ifdef USE_GMP_MPFR
        config.precision = 4; /* FB_PRECISION_ARBITRARY */
        config.mpfr_config = fb_mpfr_config_custom(4096, 0);
#endif
    }
    /* Default "IEEE754" is already set in fb_operation_config_default */

    return config;
}

FBR_EXPORT int fb_precision_list_presets(fb_precision_preset_t *presets, int max_count) {
    if (!presets || max_count <= 0) {
        return 0;
    }

    int count = 0;

    /* IEEE754 preset */
    if (count < max_count) {
        presets[count].name = "IEEE754";
        presets[count].config = fb_operation_config_default(1); /* FB_PRECISION_DOUBLE */
        count++;
    }

#ifdef USE_GMP_MPFR
    /* EXTENDED preset */
    if (count < max_count) {
        presets[count].name = "EXTENDED";
        presets[count].config = fb_precision_get_preset("EXTENDED");
        count++;
    }

    /* MAXIMUM preset */
    if (count < max_count) {
        presets[count].name = "MAXIMUM";
        presets[count].config = fb_precision_get_preset("MAXIMUM");
        count++;
    }
#endif

    return count;
}

