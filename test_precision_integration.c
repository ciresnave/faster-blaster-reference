/**
 * @file test_precision_integration.c
 * @brief Integration test for precision infrastructure
 *
 * Tests dispatch initialization, capability queries, and version reporting
 */

#include "faster-blaster/precision_config.h"
#include "faster-blaster/precision_dispatch.h"
#include "faster-blaster/precision_types.h"
#include <stdio.h>


int main(void) {
    printf("=== Precision Infrastructure Integration Test ===\n\n");

    /* ===== Initialization ===== */
    printf("[1] Testing initialization...\n");
    fb_blas_status_t status = fb_precision_init();
    printf("    fb_precision_init() returned: %d (FB_SUCCESS=0)\n", status);
    printf("    fb_precision_is_initialized(): %d\n\n", fb_precision_is_initialized());

    /* ===== Capability Queries ===== */
    printf("[2] Testing capability queries...\n");
    unsigned long max_bits = fb_precision_max_bits();
    printf("    fb_precision_max_bits(): %lu\n", max_bits);
    printf("    Expected: 1000000 with GMP/MPFR, 64 without\n\n");

    /* ===== Version Information ===== */
    printf("[3] Testing version information...\n");
    int mpfr_major, mpfr_minor, mpfr_patch;
    fb_mpfr_version(&mpfr_major, &mpfr_minor, &mpfr_patch);
    printf("    MPFR version: %d.%d.%d\n", mpfr_major, mpfr_minor, mpfr_patch);

    int gmp_major, gmp_minor, gmp_patch;
    fb_gmp_version(&gmp_major, &gmp_minor, &gmp_patch);
    printf("    GMP version: %d.%d.%d\n", gmp_major, gmp_minor, gmp_patch);
    printf("    (Note: GMP returns 0,0,0 - version available at runtime via __gmp_version string)\n\n");

    /* ===== Precision Type Queries ===== */
    printf("[4] Testing precision type queries...\n");

    printf("    Float:\n");
    printf("      size: %zu\n", fb_precision_size(FB_PRECISION_FLOAT));
    printf("      name: %s\n", fb_precision_name(FB_PRECISION_FLOAT));
    printf("      is_complex: %d\n", fb_precision_is_complex(FB_PRECISION_FLOAT));

    printf("    Complex Float:\n");
    printf("      size: %zu\n", fb_precision_size(FB_PRECISION_COMPLEX_FLOAT));
    printf("      name: %s\n", fb_precision_name(FB_PRECISION_COMPLEX_FLOAT));
    printf("      is_complex: %d\n", fb_precision_is_complex(FB_PRECISION_COMPLEX_FLOAT));
    printf("      base: %s\n", fb_precision_name(fb_precision_base(FB_PRECISION_COMPLEX_FLOAT)));

    printf("    Double:\n");
    printf("      size: %zu\n", fb_precision_size(FB_PRECISION_DOUBLE));
    printf("      name: %s\n", fb_precision_name(FB_PRECISION_DOUBLE));
    printf("      is_complex: %d\n\n", fb_precision_is_complex(FB_PRECISION_DOUBLE));

    /* ===== Configuration Management ===== */
    printf("[5] Testing configuration management...\n");

    fb_mpfr_config_t default_config = fb_mpfr_config_default();
    printf("    Default config precision: %lu bits\n", default_config.precision);

    fb_mpfr_config_t high_config = fb_mpfr_config_high();
    printf("    High precision config: %lu bits\n", high_config.precision);

    fb_mpfr_config_t custom = fb_mpfr_config_custom(512, MPFR_RNDN);
    printf("    Custom config (512 bits): %lu bits\n", custom.precision);
    printf("    Custom rounding mode: %d (MPFR_RNDN=0)\n\n", custom.rounding_mode);

    /* ===== Preset System ===== */
    printf("[6] Testing preset system...\n");

    fb_mpfr_config_t preset_ieee = fb_precision_get_preset("IEEE754");
    printf("    IEEE754 preset: %lu bits\n", preset_ieee.precision);

    fb_mpfr_config_t preset_ext = fb_precision_get_preset("EXTENDED");
    printf("    EXTENDED preset: %lu bits\n", preset_ext.precision);

    fb_mpfr_config_t preset_max = fb_precision_get_preset("MAXIMUM");
    printf("    MAXIMUM preset: %lu bits\n\n", preset_max.precision);

    /* ===== Validation ===== */
    printf("[7] Testing validation...\n");

    fb_mpfr_config_t valid_config = fb_mpfr_config_custom(256, MPFR_RNDN);
    status = fb_mpfr_config_validate(&valid_config);
    printf("    Valid config (256 bits): status = %d (FB_SUCCESS=0)\n", status);

    fb_mpfr_config_t invalid_config = fb_mpfr_config_custom(10, MPFR_RNDN); /* Too small */
    status = fb_mpfr_config_validate(&invalid_config);
    printf("    Invalid config (10 bits): status = %d (should be error)\n", status);
    printf("    After validation, precision clamped to: %lu bits\n\n", invalid_config.precision);

    /* ===== Cleanup ===== */
    printf("[8] Testing cleanup...\n");
    status = fb_precision_cleanup();
    printf("    fb_precision_cleanup() returned: %d (FB_SUCCESS=0)\n", status);
    printf("    fb_precision_is_initialized() after cleanup: %d\n\n", fb_precision_is_initialized());

    printf("=== Integration Test Complete ===\n");
    return 0;
}

