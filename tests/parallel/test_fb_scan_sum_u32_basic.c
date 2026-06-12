#include "fb_parallel.h"
#include "test_common.h"

#include <stdint.h>

static void test_fb_scan_sum_u32_supports_inclusive_and_exclusive_modes(void) {
    TEST_CASE("fb_scan_sum_u32 computes prefix sums in both modes");

    const uint32_t x[3] = {2u, 1u, 3u};
    const uint64_t inclusive_expected[3] = {2u, 3u, 6u};
    const uint64_t exclusive_expected[3] = {0u, 2u, 3u};
    uint64_t y[3] = {0u, 0u, 0u};

    ASSERT_EQ_INT((int)fb_scan_sum_u32(3, x, y, 1), (int)FB_STATUS_SUCCESS,
                  "fb_scan_sum_u32 inclusive status");
    ASSERT_EQ_INT((int)y[0], (int)inclusive_expected[0], "fb_scan_sum_u32 inclusive[0]");
    ASSERT_EQ_INT((int)y[1], (int)inclusive_expected[1], "fb_scan_sum_u32 inclusive[1]");
    ASSERT_EQ_INT((int)y[2], (int)inclusive_expected[2], "fb_scan_sum_u32 inclusive[2]");

    ASSERT_EQ_INT((int)fb_scan_sum_u32(3, x, y, 0), (int)FB_STATUS_SUCCESS,
                  "fb_scan_sum_u32 exclusive status");
    ASSERT_EQ_INT((int)y[0], (int)exclusive_expected[0], "fb_scan_sum_u32 exclusive[0]");
    ASSERT_EQ_INT((int)y[1], (int)exclusive_expected[1], "fb_scan_sum_u32 exclusive[1]");
    ASSERT_EQ_INT((int)y[2], (int)exclusive_expected[2], "fb_scan_sum_u32 exclusive[2]");
}

int main(void) {
    TEST_SUITE("fb_scan_sum_u32 basic");
    reset_test_stats();

    test_fb_scan_sum_u32_supports_inclusive_and_exclusive_modes();

    print_test_summary("fb_scan_sum_u32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}