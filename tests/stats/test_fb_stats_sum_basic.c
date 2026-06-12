#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_sum_numeric_case(void) {
    TEST_CASE("fb_stats_sum accumulates mixed-sign values");

    float data[4] = {1.5F, -2.0F, 4.25F, -0.75F};
    float sum = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_sum(data, 4, &sum), (int)FB_STATUS_SUCCESS, "fb_stats_sum numeric status");
    ASSERT_EQ_FLT(sum, 3.0F, 1e-6F, "fb_stats_sum numeric result");
}

static void test_fb_stats_sum_single_value(void) {
    TEST_CASE("fb_stats_sum preserves a single value");

    float data[1] = {11.25F};
    float sum = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_sum(data, 1, &sum), (int)FB_STATUS_SUCCESS, "fb_stats_sum single-value status");
    ASSERT_EQ_FLT(sum, 11.25F, 1e-6F, "fb_stats_sum single-value result");
}

static void test_fb_stats_sum_invalid_args(void) {
    TEST_CASE("fb_stats_sum rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float sum = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_sum(NULL, 2, &sum), (int)FB_STATUS_INVALID_ARG, "fb_stats_sum rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_sum(data, 0, &sum), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_sum rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_sum(data, 2, NULL), (int)FB_STATUS_INVALID_ARG, "fb_stats_sum rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_sum_basic");
    test_fb_stats_sum_numeric_case();
    test_fb_stats_sum_single_value();
    test_fb_stats_sum_invalid_args();
    print_test_summary("fb_stats_sum_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
