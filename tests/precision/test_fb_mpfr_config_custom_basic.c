#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_mpfr_config_custom_preserves_requested_precision_and_rounding(void) {
    TEST_SUITE("fb_mpfr_config_custom basic");
    TEST_CASE("fb_mpfr_config_custom preserves requested precision and rounding mode");

    {
        fb_mpfr_config_t config = fb_mpfr_config_custom(512, 7);

        ASSERT_EQ_INT((int)config.precision, 512, "custom precision");
        ASSERT_EQ_INT((int)config.rounding_mode, 7, "custom rounding mode");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_mpfr_config_custom_preserves_requested_precision_and_rounding();
    print_test_summary("fb_mpfr_config_custom");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}