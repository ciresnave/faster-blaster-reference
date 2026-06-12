#include "fb_stats.h"
#include "test_common.h"

#include <math.h>

static void test_fb_stats_skewness_numeric_case(void) {
    TEST_CASE("fb_stats_skewness computes standardized third central moment");

    float data[3] = {1.0F, 1.0F, 2.0F};
    float skewness = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_skewness(data, 3, 4.0F / 3.0F, 2.0F / 9.0F, &skewness),
                  (int)FB_STATUS_SUCCESS, "fb_stats_skewness numeric status");
    ASSERT_EQ_FLT(skewness, sqrtf(0.5F), 1e-5F, "fb_stats_skewness numeric result");
}

static void test_fb_stats_skewness_zero_variance_boundary(void) {
    TEST_CASE("fb_stats_skewness returns zero for zero variance");

    float data[3] = {4.0F, 4.0F, 4.0F};
    float skewness = 1.0F;

    ASSERT_EQ_INT((int)fb_stats_skewness(data, 3, 4.0F, 0.0F, &skewness),
                  (int)FB_STATUS_SUCCESS, "fb_stats_skewness zero-variance status");
    ASSERT_EQ_FLT(skewness, 0.0F, 1e-6F, "fb_stats_skewness zero-variance result");
}

static void test_fb_stats_skewness_invalid_args(void) {
    TEST_CASE("fb_stats_skewness rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float skewness = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_skewness(NULL, 3, 1.0F, 1.0F, &skewness), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_skewness rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_skewness(data, 2, 1.5F, 0.25F, &skewness), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_skewness rejects too few samples");
    ASSERT_EQ_INT((int)fb_stats_skewness(data, 3, 1.0F, 1.0F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_skewness rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_skewness_basic");
    test_fb_stats_skewness_numeric_case();
    test_fb_stats_skewness_zero_variance_boundary();
    test_fb_stats_skewness_invalid_args();
    print_test_summary("fb_stats_skewness_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}