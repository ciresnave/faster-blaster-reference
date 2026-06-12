#include "blas_ieee754.h"
#include "test_common.h"


int main(void) {
    const double denormal = get_smallest_denormal_d();

    printf("=== fb_ieee754 canonical tests ===\n");

    TEST_CASE("fb_isdenormal");
    ASSERT_TRUE(fb_isdenormal(denormal) != 0, "fb_isdenormal detects DBL_TRUE_MIN");
    ASSERT_TRUE(fb_isdenormal(1.0) == 0, "fb_isdenormal rejects normal value");

    TEST_CASE("fb_isfinite");
    ASSERT_TRUE(fb_isfinite(1.0) != 0, "fb_isfinite accepts finite value");
    ASSERT_TRUE(fb_isfinite(INFINITY) == 0, "fb_isfinite rejects infinity");

    TEST_CASE("fb_isinf");
    ASSERT_TRUE(fb_isinf(INFINITY) != 0, "fb_isinf detects infinity");
    ASSERT_TRUE(fb_isinf(1.0) == 0, "fb_isinf rejects finite value");

    TEST_CASE("fb_isnan");
    ASSERT_TRUE(fb_isnan(NAN) != 0, "fb_isnan detects NaN");
    ASSERT_TRUE(fb_isnan(1.0) == 0, "fb_isnan rejects finite value");

    TEST_CASE("fb_isnormal");
    ASSERT_TRUE(fb_isnormal(1.0) != 0, "fb_isnormal detects normal value");
    ASSERT_TRUE(fb_isnormal(denormal) == 0, "fb_isnormal rejects denormal value");

    TEST_CASE("fb_nextafter");
    ASSERT_TRUE(fb_nextafter(1.0, 1) > 1.0, "fb_nextafter steps upward from 1.0");
    ASSERT_TRUE(fb_nextafter(1.0, -1) < 1.0, "fb_nextafter steps downward from 1.0");
    ASSERT_TRUE(fb_nextafter(0.0, 1) == denormal, "fb_nextafter from zero returns DBL_TRUE_MIN");

    print_test_summary("test_fb_ieee754_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}