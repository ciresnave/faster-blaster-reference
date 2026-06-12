#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_histogram_numeric_case(void) {
    TEST_CASE("fb_stats_histogram bins in-range values and includes the upper edge");

    float data[6] = {-1.0F, 0.0F, 0.5F, 1.5F, 2.5F, 3.0F};
    float bins[4] = {0.0F, 1.0F, 2.0F, 3.0F};
    float histogram[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_histogram(data, 6, bins, 3, histogram), (int)FB_STATUS_SUCCESS,
                  "fb_stats_histogram numeric status");
    ASSERT_EQ_FLT(histogram[0], 2.0F, 1e-6F, "fb_stats_histogram first bin");
    ASSERT_EQ_FLT(histogram[1], 1.0F, 1e-6F, "fb_stats_histogram second bin");
    ASSERT_EQ_FLT(histogram[2], 2.0F, 1e-6F, "fb_stats_histogram third bin");
}

static void test_fb_stats_histogram_out_of_range_boundary(void) {
    TEST_CASE("fb_stats_histogram ignores points outside the bin range");

    float data[3] = {-3.0F, -2.0F, 5.0F};
    float bins[3] = {0.0F, 1.0F, 2.0F};
    float histogram[2] = {1.0F, 1.0F};

    ASSERT_EQ_INT((int)fb_stats_histogram(data, 3, bins, 2, histogram), (int)FB_STATUS_SUCCESS,
                  "fb_stats_histogram out-of-range status");
    ASSERT_EQ_FLT(histogram[0], 0.0F, 1e-6F, "fb_stats_histogram out-of-range first bin");
    ASSERT_EQ_FLT(histogram[1], 0.0F, 1e-6F, "fb_stats_histogram out-of-range second bin");
}

static void test_fb_stats_histogram_invalid_args(void) {
    TEST_CASE("fb_stats_histogram rejects invalid arguments");

    float data[2] = {0.0F, 1.0F};
    float bins_valid[3] = {0.0F, 1.0F, 2.0F};
    float bins_invalid[3] = {1.0F, 1.0F, 1.0F};
    float histogram[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_histogram(NULL, 2, bins_valid, 2, histogram), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_histogram rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_histogram(data, 2, NULL, 2, histogram), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_histogram rejects NULL bins");
    ASSERT_EQ_INT((int)fb_stats_histogram(data, 2, bins_valid, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_histogram rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_histogram(data, 0, bins_valid, 2, histogram), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_histogram rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_histogram(data, 2, bins_valid, 0, histogram), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_histogram rejects nonpositive bin count");
    ASSERT_EQ_INT((int)fb_stats_histogram(data, 2, bins_invalid, 2, histogram), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_histogram rejects nonincreasing bin edges");
}

int main(void) {
    TEST_SUITE("fb_stats_histogram_basic");
    test_fb_stats_histogram_numeric_case();
    test_fb_stats_histogram_out_of_range_boundary();
    test_fb_stats_histogram_invalid_args();
    print_test_summary("fb_stats_histogram_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}