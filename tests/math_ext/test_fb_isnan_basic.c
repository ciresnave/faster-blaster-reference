#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_isnan_detects_nan_values(void) {
    TEST_SUITE("fb_isnan basic");
    TEST_CASE("fb_isnan detects NaN values");

    ASSERT_TRUE(fb_isnan(NAN) != 0, "fb_isnan detects NaN");
    ASSERT_TRUE(fb_isnan(1.0) == 0, "fb_isnan rejects finite value");
}

int main(void) {
    reset_test_stats();
    test_fb_isnan_detects_nan_values();
    print_test_summary("fb_isnan basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}