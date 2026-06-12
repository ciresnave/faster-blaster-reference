#include "faster-blaster/precision_config.h"
#include "test_common.h"

static void test_fb_operation_config_default_preserves_precision_and_sets_default_mpfr_config(void) {
    TEST_SUITE("fb_operation_config_default basic");
    TEST_CASE("fb_operation_config_default preserves precision and initializes MPFR config");

    {
        fb_operation_config_t config = fb_operation_config_default(FB_PRECISION_DOUBLE);

        ASSERT_EQ_INT((int)config.precision, FB_PRECISION_DOUBLE, "default precision");
        ASSERT_TRUE(config.mpfr_config.precision >= 53, "default MPFR precision should be usable");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_operation_config_default_preserves_precision_and_sets_default_mpfr_config();
    print_test_summary("fb_operation_config_default");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}