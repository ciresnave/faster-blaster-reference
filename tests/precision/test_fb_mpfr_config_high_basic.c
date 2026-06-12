#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_mpfr_config_high_returns_extended_precision_defaults(void) {
    TEST_SUITE("fb_mpfr_config_high basic");
    TEST_CASE("fb_mpfr_config_high returns the extended precision preset");

    {
        fb_mpfr_config_t config = fb_mpfr_config_high();

        ASSERT_EQ_INT((int)config.precision, 1024, "high precision bits");
        ASSERT_EQ_INT((int)config.rounding_mode, 0, "high precision rounding mode");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_mpfr_config_high_returns_extended_precision_defaults();
    print_test_summary("fb_mpfr_config_high");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}