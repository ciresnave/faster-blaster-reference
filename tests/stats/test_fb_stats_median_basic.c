#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_median_odd_count(void) {
    TEST_CASE("fb_stats_median handles an odd number of values");

    float data[5] = {3.0F, 1.0F, 4.0F, 1.0F, 5.0F};
    float median = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_median(data, 5, &median), (int)FB_STATUS_SUCCESS, "fb_stats_median odd-count status");
    ASSERT_EQ_FLT(median, 3.0F, 1e-6F, "fb_stats_median odd-count result");
}

static void test_fb_stats_median_even_count(void) {
    TEST_CASE("fb_stats_median averages the middle pair for even counts");

    float data[6] = {3.0F, 1.0F, 4.0F, 1.0F, 5.0F, 9.0F};
    float median = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_median(data, 6, &median), (int)FB_STATUS_SUCCESS, "fb_stats_median even-count status");
    ASSERT_EQ_FLT(median, 3.5F, 1e-6F, "fb_stats_median even-count result");
}

static void test_fb_stats_median_boundary_and_invalid_args(void) {
    TEST_CASE("fb_stats_median handles boundary and invalid inputs");

    float singleton[1] = {8.0F};
    float data[2] = {1.0F, 2.0F};
    float median = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_median(singleton, 1, &median), (int)FB_STATUS_SUCCESS,
                  "fb_stats_median singleton status");
    ASSERT_EQ_FLT(median, 8.0F, 1e-6F, "fb_stats_median singleton result");

    ASSERT_EQ_INT((int)fb_stats_median(NULL, 2, &median), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_median rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_median(data, 0, &median), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_median rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_median(data, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_median rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_median_basic");
    test_fb_stats_median_odd_count();
    test_fb_stats_median_even_count();
    test_fb_stats_median_boundary_and_invalid_args();
    print_test_summary("fb_stats_median_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
