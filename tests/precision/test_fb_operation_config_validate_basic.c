#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_operation_config_validate_accepts_defaults_and_rejects_invalid_configs(void) {
    TEST_SUITE("fb_operation_config_validate basic");
    TEST_CASE("fb_operation_config_validate accepts defaults and rejects invalid configs");

    {
        fb_operation_config_t valid = fb_operation_config_default(FB_PRECISION_FLOAT);
        fb_operation_config_t invalid_precision = fb_operation_config_default(FB_PRECISION_FLOAT);
        fb_operation_config_t invalid_mpfr = fb_operation_config_default(FB_PRECISION_ARBITRARY);

        invalid_precision.precision = (fb_precision_t)99;
        invalid_mpfr.mpfr_config.precision = 0;

        ASSERT_EQ_INT(fb_operation_config_validate(&valid), 1, "default config is valid");
        ASSERT_EQ_INT(fb_operation_config_validate(NULL), 0, "null config is invalid");
        ASSERT_EQ_INT(fb_operation_config_validate(&invalid_precision), 0, "out-of-range precision is invalid");
        ASSERT_EQ_INT(fb_operation_config_validate(&invalid_mpfr), 0, "invalid MPFR config is rejected");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_operation_config_validate_accepts_defaults_and_rejects_invalid_configs();
    print_test_summary("fb_operation_config_validate");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}