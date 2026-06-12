#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_histogram_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_histogram_d basic");
    TEST_CASE("fb_histogram_d rejects invalid arguments");

    const double x[4] = {0.1, 0.5, 0.9, 1.5};
    uint64_t bins[2] = {0, 0};

    ASSERT_EQ_INT((int)fb_histogram_d(4, NULL, 0.0, 2.0, 2, bins), (int)FB_STATUS_INVALID_ARG,
                  "fb_histogram_d rejects null input");
    ASSERT_EQ_INT((int)fb_histogram_d(4, x, 0.0, 2.0, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_histogram_d rejects null bins");
    ASSERT_EQ_INT((int)fb_histogram_d(4, x, 2.0, 0.0, 2, bins), (int)FB_STATUS_INVALID_ARG,
                  "fb_histogram_d rejects inverted range");
    ASSERT_EQ_INT((int)fb_histogram_d(4, x, 0.0, 2.0, 0, bins), (int)FB_STATUS_INVALID_ARG,
                  "fb_histogram_d rejects nonpositive bin count");
}

static void test_fb_histogram_d_counts_values_into_bins(void) {
    TEST_CASE("fb_histogram_d counts values into bins");

    const double x[4] = {0.1, 0.5, 0.9, 1.5};
    uint64_t bins[2] = {0, 0};

    ASSERT_EQ_INT((int)fb_histogram_d(4, x, 0.0, 2.0, 2, bins), (int)FB_STATUS_SUCCESS,
                  "fb_histogram_d status");
    ASSERT_EQ_INT((int)bins[0], 3, "fb_histogram_d first bin count");
    ASSERT_EQ_INT((int)bins[1], 1, "fb_histogram_d second bin count");
}

int main(void) {
    reset_test_stats();
    test_fb_histogram_d_rejects_invalid_args();
    test_fb_histogram_d_counts_values_into_bins();
    print_test_summary("fb_histogram_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}