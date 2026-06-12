#include "fb_parallel.h"
#include "test_common.h"

#include <float.h>

static void test_fb_scan_max_s_supports_inclusive_and_exclusive_modes(void) {
    TEST_CASE("fb_scan_max_s computes prefix maxima in both modes");

    const float x[3] = {1.0f, 3.0f, 2.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_scan_max_s(3, x, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_max_s inclusive status");
    ASSERT_EQ_FLT(y[0], 1.0f, 1e-6f, "fb_scan_max_s inclusive[0]");
    ASSERT_EQ_FLT(y[1], 3.0f, 1e-6f, "fb_scan_max_s inclusive[1]");
    ASSERT_EQ_FLT(y[2], 3.0f, 1e-6f, "fb_scan_max_s inclusive[2]");

    ASSERT_EQ_INT((int)fb_scan_max_s(3, x, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_max_s exclusive status");
    ASSERT_EQ_FLT(y[0], -FLT_MAX, 0.0f, "fb_scan_max_s exclusive[0]");
    ASSERT_EQ_FLT(y[1], 1.0f, 1e-6f, "fb_scan_max_s exclusive[1]");
    ASSERT_EQ_FLT(y[2], 3.0f, 1e-6f, "fb_scan_max_s exclusive[2]");
}

int main(void) {
    TEST_SUITE("fb_scan_max_s basic");
    reset_test_stats();

    test_fb_scan_max_s_supports_inclusive_and_exclusive_modes();

    print_test_summary("fb_scan_max_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}