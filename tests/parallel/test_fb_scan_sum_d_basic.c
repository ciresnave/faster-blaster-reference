#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scan_sum_d_supports_inclusive_and_exclusive_modes(void) {
    TEST_CASE("fb_scan_sum_d computes prefix sums in both modes");

    const double x[3] = {2.5, -1.5, 3.0};
    const double inclusive_expected[3] = {2.5, 1.0, 4.0};
    const double exclusive_expected[3] = {0.0, 2.5, 1.0};
    double y[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_scan_sum_d(3, x, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_sum_d inclusive status");
    ASSERT_EQ_DBL(y[0], inclusive_expected[0], 1e-12, "fb_scan_sum_d inclusive[0]");
    ASSERT_EQ_DBL(y[1], inclusive_expected[1], 1e-12, "fb_scan_sum_d inclusive[1]");
    ASSERT_EQ_DBL(y[2], inclusive_expected[2], 1e-12, "fb_scan_sum_d inclusive[2]");

    ASSERT_EQ_INT((int)fb_scan_sum_d(3, x, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_sum_d exclusive status");
    ASSERT_EQ_DBL(y[0], exclusive_expected[0], 1e-12, "fb_scan_sum_d exclusive[0]");
    ASSERT_EQ_DBL(y[1], exclusive_expected[1], 1e-12, "fb_scan_sum_d exclusive[1]");
    ASSERT_EQ_DBL(y[2], exclusive_expected[2], 1e-12, "fb_scan_sum_d exclusive[2]");
}

int main(void) {
    TEST_SUITE("fb_scan_sum_d basic");
    reset_test_stats();

    test_fb_scan_sum_d_supports_inclusive_and_exclusive_modes();

    print_test_summary("fb_scan_sum_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}