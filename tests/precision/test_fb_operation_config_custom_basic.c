#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_operation_config_custom_preserves_requested_precision_and_mpfr_precision(void) {
    TEST_SUITE("fb_operation_config_custom basic");
    TEST_CASE("fb_operation_config_custom preserves precision and custom MPFR precision");

    {
        fb_operation_config_t config = fb_operation_config_custom(FB_PRECISION_ARBITRARY, 512);

        ASSERT_EQ_INT((int)config.precision, FB_PRECISION_ARBITRARY, "custom precision");
        ASSERT_EQ_INT((int)config.mpfr_config.precision, 512, "custom MPFR precision");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_operation_config_custom_preserves_requested_precision_and_mpfr_precision();
    print_test_summary("fb_operation_config_custom");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}