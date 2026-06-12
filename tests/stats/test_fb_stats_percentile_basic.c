#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_percentile_numeric_case(void) {
    TEST_CASE("fb_stats_percentile maps percent values to quantiles");

    float data[4] = {4.0F, 1.0F, 3.0F, 2.0F};
    float result = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_percentile(data, 4, 75.0F, &result), (int)FB_STATUS_SUCCESS,
                  "fb_stats_percentile numeric status");
    ASSERT_EQ_FLT(result, 3.25F, 1e-6F, "fb_stats_percentile numeric result");
}

static void test_fb_stats_percentile_boundary_cases(void) {
    TEST_CASE("fb_stats_percentile handles the endpoints of the percentile range");

    float data[4] = {4.0F, 1.0F, 3.0F, 2.0F};
    float result = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_percentile(data, 4, 0.0F, &result), (int)FB_STATUS_SUCCESS,
                  "fb_stats_percentile zero-percent status");
    ASSERT_EQ_FLT(result, 1.0F, 1e-6F, "fb_stats_percentile zero-percent result");

    ASSERT_EQ_INT((int)fb_stats_percentile(data, 4, 100.0F, &result), (int)FB_STATUS_SUCCESS,
                  "fb_stats_percentile hundred-percent status");
    ASSERT_EQ_FLT(result, 4.0F, 1e-6F, "fb_stats_percentile hundred-percent result");
}

static void test_fb_stats_percentile_invalid_args(void) {
    TEST_CASE("fb_stats_percentile rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float result = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_percentile(NULL, 2, 50.0F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_percentile rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_percentile(data, 2, 50.0F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_percentile rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_percentile(data, 0, 50.0F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_percentile rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_percentile(data, 2, -5.0F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_percentile rejects negative percentiles");
    ASSERT_EQ_INT((int)fb_stats_percentile(data, 2, 105.0F, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_percentile rejects percentiles above 100");
}

int main(void) {
    TEST_SUITE("fb_stats_percentile_basic");
    test_fb_stats_percentile_numeric_case();
    test_fb_stats_percentile_boundary_cases();
    test_fb_stats_percentile_invalid_args();
    print_test_summary("fb_stats_percentile_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}