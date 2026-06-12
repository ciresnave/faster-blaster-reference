#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scan_prod_d_supports_inclusive_and_exclusive_modes(void) {
    TEST_CASE("fb_scan_prod_d computes prefix products in both modes");

    const double x[3] = {2.5, -1.0, 4.0};
    double y[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_scan_prod_d(3, x, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_prod_d inclusive status");
    ASSERT_EQ_DBL(y[0], 2.5, 1e-12, "fb_scan_prod_d inclusive[0]");
    ASSERT_EQ_DBL(y[1], -2.5, 1e-12, "fb_scan_prod_d inclusive[1]");
    ASSERT_EQ_DBL(y[2], -10.0, 1e-12, "fb_scan_prod_d inclusive[2]");

    ASSERT_EQ_INT((int)fb_scan_prod_d(3, x, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_prod_d exclusive status");
    ASSERT_EQ_DBL(y[0], 1.0, 1e-12, "fb_scan_prod_d exclusive[0]");
    ASSERT_EQ_DBL(y[1], 2.5, 1e-12, "fb_scan_prod_d exclusive[1]");
    ASSERT_EQ_DBL(y[2], -2.5, 1e-12, "fb_scan_prod_d exclusive[2]");
}

int main(void) {
    TEST_SUITE("fb_scan_prod_d basic");
    reset_test_stats();

    test_fb_scan_prod_d_supports_inclusive_and_exclusive_modes();

    print_test_summary("fb_scan_prod_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}