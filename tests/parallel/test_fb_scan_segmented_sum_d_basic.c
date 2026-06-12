#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scan_segmented_sum_d_resets_on_segment_flags(void) {
    TEST_CASE("fb_scan_segmented_sum_d resets the accumulator at segment boundaries");

    const double x[4] = {1.5, 2.0, 4.0, -1.0};
    const int flags[4] = {1, 0, 1, 0};
    double y[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_scan_segmented_sum_d(4, x, flags, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_segmented_sum_d inclusive status");
    ASSERT_EQ_DBL(y[0], 1.5, 1e-12, "fb_scan_segmented_sum_d inclusive[0]");
    ASSERT_EQ_DBL(y[1], 3.5, 1e-12, "fb_scan_segmented_sum_d inclusive[1]");
    ASSERT_EQ_DBL(y[2], 4.0, 1e-12, "fb_scan_segmented_sum_d inclusive[2]");
    ASSERT_EQ_DBL(y[3], 3.0, 1e-12, "fb_scan_segmented_sum_d inclusive[3]");

    ASSERT_EQ_INT((int)fb_scan_segmented_sum_d(4, x, flags, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_segmented_sum_d exclusive status");
    ASSERT_EQ_DBL(y[0], 0.0, 1e-12, "fb_scan_segmented_sum_d exclusive[0]");
    ASSERT_EQ_DBL(y[1], 1.5, 1e-12, "fb_scan_segmented_sum_d exclusive[1]");
    ASSERT_EQ_DBL(y[2], 0.0, 1e-12, "fb_scan_segmented_sum_d exclusive[2]");
    ASSERT_EQ_DBL(y[3], 4.0, 1e-12, "fb_scan_segmented_sum_d exclusive[3]");
}

int main(void) {
    TEST_SUITE("fb_scan_segmented_sum_d basic");
    reset_test_stats();

    test_fb_scan_segmented_sum_d_resets_on_segment_flags();

    print_test_summary("fb_scan_segmented_sum_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}