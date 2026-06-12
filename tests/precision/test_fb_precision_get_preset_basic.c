#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_get_preset_basic");

    TEST_CASE("fb_precision_get_preset NULL and invalid names");
    fb_operation_config_t null_cfg = fb_precision_get_preset(NULL);
    fb_operation_config_t invalid_cfg = fb_precision_get_preset("UNKNOWN_PRESET");
    ASSERT_EQ_INT((int)null_cfg.precision, (int)FB_PRECISION_FLOAT, "NULL preset falls back to default precision");
    ASSERT_EQ_INT((int)null_cfg.mpfr_config.precision, 256, "NULL preset uses default MPFR precision");
    ASSERT_EQ_INT((int)invalid_cfg.precision, (int)null_cfg.precision, "invalid preset falls back to default precision");
    ASSERT_EQ_INT((int)invalid_cfg.mpfr_config.precision, (int)null_cfg.mpfr_config.precision,
                  "invalid preset falls back to default MPFR precision");

    TEST_CASE("fb_precision_get_preset named presets");
    fb_operation_config_t ieee_cfg = fb_precision_get_preset("IEEE754");
    fb_operation_config_t extended_cfg = fb_precision_get_preset("EXTENDED");
    fb_operation_config_t maximum_cfg = fb_precision_get_preset("MAXIMUM");
    ASSERT_EQ_INT((int)ieee_cfg.precision, (int)FB_PRECISION_FLOAT, "IEEE754 preset matches current default precision");

#if FB_USE_GMP_MPFR
    ASSERT_EQ_INT((int)extended_cfg.precision, (int)FB_PRECISION_ARBITRARY, "EXTENDED uses arbitrary precision");
    ASSERT_EQ_INT((int)extended_cfg.mpfr_config.precision, 1024, "EXTENDED uses 1024-bit precision");
    ASSERT_EQ_INT((int)maximum_cfg.precision, (int)FB_PRECISION_ARBITRARY, "MAXIMUM uses arbitrary precision");
    ASSERT_EQ_INT((int)maximum_cfg.mpfr_config.precision, 4096, "MAXIMUM uses 4096-bit precision");
#else
    ASSERT_EQ_INT((int)extended_cfg.precision, (int)FB_PRECISION_FLOAT, "EXTENDED falls back without GMP/MPFR");
    ASSERT_EQ_INT((int)extended_cfg.mpfr_config.precision, 256, "EXTENDED keeps default precision without GMP/MPFR");
    ASSERT_EQ_INT((int)maximum_cfg.precision, (int)FB_PRECISION_FLOAT, "MAXIMUM falls back without GMP/MPFR");
    ASSERT_EQ_INT((int)maximum_cfg.mpfr_config.precision, 256, "MAXIMUM keeps default precision without GMP/MPFR");
#endif

    print_test_summary("fb_precision_get_preset_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
