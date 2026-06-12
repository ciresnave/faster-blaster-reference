#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_quantile_numeric_case(void) {
    TEST_CASE("fb_stats_quantile interpolates between sorted samples");

    float data[4] = {4.0F, 1.0F, 3.0F, 2.0F};
    float result = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_quantile(data, 4, 0.25F, &result), (int)FB_STATUS_SUCCESS,
                  "fb_stats_quantile numeric status");
    ASSERT_EQ_FLT(result, 1.75F, 1e-6F, "fb_stats_quantile numeric result");
}

static void test_fb_stats_quantile_boundary_cases(void) {
    TEST_CASE("fb_stats_quantile handles the endpoints of the quantile range");

    float data[4] = {4.0F, 1.0F, 3.0F, 2.0F};
    float result = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_quantile(data, 4, 0.0F, &result), (int)FB_STATUS_SUCCESS,
                  "fb_stats_quantile minimum status");
    ASSERT_EQ_FLT(result, 1.0F, 1e-6F, "fb_stats_quantile minimum result");

    ASSERT_EQ_INT((int)fb_stats_quantile(data, 4, 1.0F, &result), (int)FB_STATUS_SUCCESS,
                  "fb_stats_quantile maximum status");
    ASSERT_EQ_FLT(result, 4.0F, 1e-6F, "fb_stats_quantile maximum result");
}

static void test_fb_stats_quantile_invalid_args(void) {
    TEST_CASE("fb_stats_quantile rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float result = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_quantile(NULL, 2, 0.5F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quantile rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_quantile(data, 2, 0.5F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quantile rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_quantile(data, 0, 0.5F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quantile rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_quantile(data, 2, -0.1F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quantile rejects values below zero");
    ASSERT_EQ_INT((int)fb_stats_quantile(data, 2, 1.1F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quantile rejects values above one");
}

int main(void) {
    TEST_SUITE("fb_stats_quantile_basic");
    test_fb_stats_quantile_numeric_case();
    test_fb_stats_quantile_boundary_cases();
    test_fb_stats_quantile_invalid_args();
    print_test_summary("fb_stats_quantile_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}