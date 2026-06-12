#include "blas_ieee754.h"
#include "test_common.h"

static void test_fb_isdenormal_detects_subnormal_values(void) {
    const double denormal = get_smallest_denormal_d();

    TEST_SUITE("fb_isdenormal basic");
    TEST_CASE("fb_isdenormal detects subnormal values");

    ASSERT_TRUE(fb_isdenormal(denormal) != 0, "fb_isdenormal detects DBL_TRUE_MIN");
    ASSERT_TRUE(fb_isdenormal(1.0) == 0, "fb_isdenormal rejects normal value");
}

int main(void) {
    reset_test_stats();
    test_fb_isdenormal_detects_subnormal_values();
    print_test_summary("fb_isdenormal basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}