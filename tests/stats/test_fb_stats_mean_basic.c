#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_mean_numeric_case(void) {
    TEST_CASE("fb_stats_mean computes the arithmetic mean");

    float data[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float mean = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_mean(data, 5, &mean), (int)FB_STATUS_SUCCESS, "fb_stats_mean numeric status");
    ASSERT_EQ_FLT(mean, 3.0F, 1e-6F, "fb_stats_mean numeric result");
}

static void test_fb_stats_mean_single_value(void) {
    TEST_CASE("fb_stats_mean preserves a single value");

    float data[1] = {-7.5F};
    float mean = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_mean(data, 1, &mean), (int)FB_STATUS_SUCCESS, "fb_stats_mean single-value status");
    ASSERT_EQ_FLT(mean, -7.5F, 1e-6F, "fb_stats_mean single-value result");
}

static void test_fb_stats_mean_invalid_args(void) {
    TEST_CASE("fb_stats_mean rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float mean = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_mean(NULL, 2, &mean), (int)FB_STATUS_INVALID_ARG, "fb_stats_mean rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_mean(data, 0, &mean), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_mean rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_mean(data, 2, NULL), (int)FB_STATUS_INVALID_ARG, "fb_stats_mean rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_mean_basic");
    test_fb_stats_mean_numeric_case();
    test_fb_stats_mean_single_value();
    test_fb_stats_mean_invalid_args();
    print_test_summary("fb_stats_mean_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
