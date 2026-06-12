#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_histogram_s_bins_values_on_uniform_range(void) {
    TEST_CASE("fb_histogram_s bins in-range values and clamps xmax into the final bin");

    const float x[6] = {-1.0f, 0.0f, 0.5f, 1.0f, 2.0f, 3.0f};
    uint64_t bins[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_histogram_s(6, x, 0.0f, 2.0f, 4, bins),
                  (int)FB_STATUS_SUCCESS,
                  "fb_histogram_s status");
    ASSERT_EQ_INT((int)bins[0], 1, "fb_histogram_s bin 0");
    ASSERT_EQ_INT((int)bins[1], 1, "fb_histogram_s bin 1");
    ASSERT_EQ_INT((int)bins[2], 1, "fb_histogram_s bin 2");
    ASSERT_EQ_INT((int)bins[3], 1, "fb_histogram_s bin 3");
}

static void test_fb_histogram_s_invalid_args(void) {
    TEST_CASE("fb_histogram_s rejects invalid arguments");

    const float x[1] = {0.0f};
    uint64_t bins[1] = {0};

    ASSERT_EQ_INT((int)fb_histogram_s(1, x, 1.0f, 1.0f, 1, bins),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_histogram_s rejects non-increasing range");
}

int main(void) {
    TEST_SUITE("fb_histogram_s basic");
    reset_test_stats();

    test_fb_histogram_s_bins_values_on_uniform_range();
    test_fb_histogram_s_invalid_args();

    print_test_summary("fb_histogram_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}