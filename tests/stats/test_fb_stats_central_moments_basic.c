#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_central_moments_numeric_case(void) {
    TEST_CASE("fb_stats_central_moments computes moments about the supplied mean");

    float data[3] = {1.0F, 2.0F, 3.0F};
    float moments[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_central_moments(data, 3, 2.0F, 3, moments),
                  (int)FB_STATUS_SUCCESS, "fb_stats_central_moments numeric status");
    ASSERT_EQ_FLT(moments[0], 0.0F, 1e-5F, "fb_stats_central_moments first moment");
    ASSERT_EQ_FLT(moments[1], 2.0F / 3.0F, 1e-5F, "fb_stats_central_moments second moment");
    ASSERT_EQ_FLT(moments[2], 0.0F, 1e-5F, "fb_stats_central_moments third moment");
}

static void test_fb_stats_central_moments_single_value_boundary(void) {
    TEST_CASE("fb_stats_central_moments handles a single centered value");

    float data[1] = {5.0F};
    float moments[3] = {1.0F, 1.0F, 1.0F};

    ASSERT_EQ_INT((int)fb_stats_central_moments(data, 1, 5.0F, 3, moments),
                  (int)FB_STATUS_SUCCESS, "fb_stats_central_moments single-value status");
    ASSERT_EQ_FLT(moments[0], 0.0F, 1e-6F, "fb_stats_central_moments single-value first moment");
    ASSERT_EQ_FLT(moments[1], 0.0F, 1e-6F, "fb_stats_central_moments single-value second moment");
    ASSERT_EQ_FLT(moments[2], 0.0F, 1e-6F, "fb_stats_central_moments single-value third moment");
}

static void test_fb_stats_central_moments_invalid_args(void) {
    TEST_CASE("fb_stats_central_moments rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float moments[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_central_moments(NULL, 2, 1.5F, 2, moments),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_central_moments rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_central_moments(data, 2, 1.5F, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_central_moments rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_central_moments(data, 0, 1.5F, 2, moments),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_central_moments rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_central_moments(data, 2, 1.5F, 0, moments),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_central_moments rejects nonpositive order");
}

int main(void) {
    TEST_SUITE("fb_stats_central_moments_basic");
    test_fb_stats_central_moments_numeric_case();
    test_fb_stats_central_moments_single_value_boundary();
    test_fb_stats_central_moments_invalid_args();
    print_test_summary("fb_stats_central_moments_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
