#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_covariance_numeric_case(void) {
    TEST_CASE("fb_stats_covariance computes sample covariance");

    float x[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {2.0F, 4.0F, 6.0F};
    float covariance = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_covariance(x, y, 3, &covariance), (int)FB_STATUS_SUCCESS,
                  "fb_stats_covariance numeric status");
    ASSERT_EQ_FLT(covariance, 2.0F, 1e-5F, "fb_stats_covariance numeric result");
}

static void test_fb_stats_covariance_two_sample_boundary(void) {
    TEST_CASE("fb_stats_covariance handles the smallest valid sample count");

    float x[2] = {1.0F, 3.0F};
    float y[2] = {2.0F, 8.0F};
    float covariance = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_covariance(x, y, 2, &covariance), (int)FB_STATUS_SUCCESS,
                  "fb_stats_covariance two-sample status");
    ASSERT_EQ_FLT(covariance, 6.0F, 1e-5F, "fb_stats_covariance two-sample result");
}

static void test_fb_stats_covariance_invalid_args(void) {
    TEST_CASE("fb_stats_covariance rejects invalid arguments");

    float x[2] = {1.0F, 2.0F};
    float y[2] = {3.0F, 4.0F};
    float covariance = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_covariance(NULL, y, 2, &covariance), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_covariance rejects NULL x");
    ASSERT_EQ_INT((int)fb_stats_covariance(x, NULL, 2, &covariance), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_covariance rejects NULL y");
    ASSERT_EQ_INT((int)fb_stats_covariance(x, y, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_covariance rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_covariance(x, y, 1, &covariance), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_covariance rejects too few samples");
}

int main(void) {
    TEST_SUITE("fb_stats_covariance_basic");
    test_fb_stats_covariance_numeric_case();
    test_fb_stats_covariance_two_sample_boundary();
    test_fb_stats_covariance_invalid_args();
    print_test_summary("fb_stats_covariance_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
