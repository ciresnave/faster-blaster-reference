#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scan_sum_s_supports_inclusive_and_exclusive_modes(void) {
    TEST_CASE("fb_scan_sum_s computes prefix sums in both modes");

    const float x[3] = {2.0f, -1.0f, 3.0f};
    const float inclusive_expected[3] = {2.0f, 1.0f, 4.0f};
    const float exclusive_expected[3] = {0.0f, 2.0f, 1.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_scan_sum_s(3, x, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_sum_s inclusive status");
    ASSERT_EQ_FLT(y[0], inclusive_expected[0], 1e-6f, "fb_scan_sum_s inclusive[0]");
    ASSERT_EQ_FLT(y[1], inclusive_expected[1], 1e-6f, "fb_scan_sum_s inclusive[1]");
    ASSERT_EQ_FLT(y[2], inclusive_expected[2], 1e-6f, "fb_scan_sum_s inclusive[2]");

    ASSERT_EQ_INT((int)fb_scan_sum_s(3, x, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_sum_s exclusive status");
    ASSERT_EQ_FLT(y[0], exclusive_expected[0], 1e-6f, "fb_scan_sum_s exclusive[0]");
    ASSERT_EQ_FLT(y[1], exclusive_expected[1], 1e-6f, "fb_scan_sum_s exclusive[1]");
    ASSERT_EQ_FLT(y[2], exclusive_expected[2], 1e-6f, "fb_scan_sum_s exclusive[2]");
}

int main(void) {
    TEST_SUITE("fb_scan_sum_s basic");
    reset_test_stats();

    test_fb_scan_sum_s_supports_inclusive_and_exclusive_modes();

    print_test_summary("fb_scan_sum_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}