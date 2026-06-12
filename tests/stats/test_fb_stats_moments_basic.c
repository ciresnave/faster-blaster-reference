#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_moments_numeric_case(void) {
    TEST_CASE("fb_stats_moments computes central moments about the sample mean");

    float data[3] = {1.0F, 2.0F, 3.0F};
    float moments[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_moments(data, 3, moments, 3), (int)FB_STATUS_SUCCESS,
                  "fb_stats_moments numeric status");
    ASSERT_EQ_FLT(moments[0], 0.0F, 1e-5F, "fb_stats_moments first moment");
    ASSERT_EQ_FLT(moments[1], 2.0F / 3.0F, 1e-5F, "fb_stats_moments second moment");
    ASSERT_EQ_FLT(moments[2], 0.0F, 1e-5F, "fb_stats_moments third moment");
}

static void test_fb_stats_moments_single_value_boundary(void) {
    TEST_CASE("fb_stats_moments handles a single value");

    float data[1] = {9.0F};
    float moments[3] = {1.0F, 1.0F, 1.0F};

    ASSERT_EQ_INT((int)fb_stats_moments(data, 1, moments, 3), (int)FB_STATUS_SUCCESS,
                  "fb_stats_moments single-value status");
    ASSERT_EQ_FLT(moments[0], 0.0F, 1e-6F, "fb_stats_moments single-value first moment");
    ASSERT_EQ_FLT(moments[1], 0.0F, 1e-6F, "fb_stats_moments single-value second moment");
    ASSERT_EQ_FLT(moments[2], 0.0F, 1e-6F, "fb_stats_moments single-value third moment");
}

static void test_fb_stats_moments_invalid_args(void) {
    TEST_CASE("fb_stats_moments rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float moments[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_moments(NULL, 2, moments, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_moments rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_moments(data, 2, NULL, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_moments rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_moments(data, 0, moments, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_moments rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_moments(data, 2, moments, 0), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_moments rejects nonpositive order");
}

int main(void) {
    TEST_SUITE("fb_stats_moments_basic");
    test_fb_stats_moments_numeric_case();
    test_fb_stats_moments_single_value_boundary();
    test_fb_stats_moments_invalid_args();
    print_test_summary("fb_stats_moments_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}