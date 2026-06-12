#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scan_segmented_sum_s_resets_on_segment_flags(void) {
    TEST_CASE("fb_scan_segmented_sum_s resets the accumulator at segment boundaries");

    const float x[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
    const int flags[5] = {1, 0, 1, 0, 0};
    float y[5] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_scan_segmented_sum_s(5, x, flags, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_segmented_sum_s inclusive status");
    ASSERT_EQ_FLT(y[0], 1.0f, 1e-6f, "fb_scan_segmented_sum_s inclusive[0]");
    ASSERT_EQ_FLT(y[1], 3.0f, 1e-6f, "fb_scan_segmented_sum_s inclusive[1]");
    ASSERT_EQ_FLT(y[2], 3.0f, 1e-6f, "fb_scan_segmented_sum_s inclusive[2]");
    ASSERT_EQ_FLT(y[3], 7.0f, 1e-6f, "fb_scan_segmented_sum_s inclusive[3]");
    ASSERT_EQ_FLT(y[4], 12.0f, 1e-6f, "fb_scan_segmented_sum_s inclusive[4]");

    ASSERT_EQ_INT((int)fb_scan_segmented_sum_s(5, x, flags, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_segmented_sum_s exclusive status");
    ASSERT_EQ_FLT(y[0], 0.0f, 1e-6f, "fb_scan_segmented_sum_s exclusive[0]");
    ASSERT_EQ_FLT(y[1], 1.0f, 1e-6f, "fb_scan_segmented_sum_s exclusive[1]");
    ASSERT_EQ_FLT(y[2], 0.0f, 1e-6f, "fb_scan_segmented_sum_s exclusive[2]");
    ASSERT_EQ_FLT(y[3], 3.0f, 1e-6f, "fb_scan_segmented_sum_s exclusive[3]");
    ASSERT_EQ_FLT(y[4], 7.0f, 1e-6f, "fb_scan_segmented_sum_s exclusive[4]");
}

int main(void) {
    TEST_SUITE("fb_scan_segmented_sum_s basic");
    reset_test_stats();

    test_fb_scan_segmented_sum_s_resets_on_segment_flags();

    print_test_summary("fb_scan_segmented_sum_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}