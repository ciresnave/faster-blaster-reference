#include "fb_parallel.h"
#include "test_common.h"

#include <float.h>

static void test_fb_scan_max_d_supports_inclusive_and_exclusive_modes(void) {
    TEST_CASE("fb_scan_max_d computes prefix maxima in both modes");

    const double x[3] = {1.5, 3.25, 2.0};
    double y[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_scan_max_d(3, x, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_max_d inclusive status");
    ASSERT_EQ_DBL(y[0], 1.5, 1e-12, "fb_scan_max_d inclusive[0]");
    ASSERT_EQ_DBL(y[1], 3.25, 1e-12, "fb_scan_max_d inclusive[1]");
    ASSERT_EQ_DBL(y[2], 3.25, 1e-12, "fb_scan_max_d inclusive[2]");

    ASSERT_EQ_INT((int)fb_scan_max_d(3, x, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_max_d exclusive status");
    ASSERT_EQ_DBL(y[0], -DBL_MAX, 0.0, "fb_scan_max_d exclusive[0]");
    ASSERT_EQ_DBL(y[1], 1.5, 1e-12, "fb_scan_max_d exclusive[1]");
    ASSERT_EQ_DBL(y[2], 3.25, 1e-12, "fb_scan_max_d exclusive[2]");
}

int main(void) {
    TEST_SUITE("fb_scan_max_d basic");
    reset_test_stats();

    test_fb_scan_max_d_supports_inclusive_and_exclusive_modes();

    print_test_summary("fb_scan_max_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}