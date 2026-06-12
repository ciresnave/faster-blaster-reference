#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_iqr_numeric_case(void) {
    TEST_CASE("fb_stats_iqr computes the interquartile range");

    float data[5] = {1.0F, 2.0F, 2.0F, 3.0F, 100.0F};
    float iqr = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_iqr(data, 5, &iqr), (int)FB_STATUS_SUCCESS,
                  "fb_stats_iqr numeric status");
    ASSERT_EQ_FLT(iqr, 1.0F, 1e-6F, "fb_stats_iqr numeric result");
}

static void test_fb_stats_iqr_single_value_boundary(void) {
    TEST_CASE("fb_stats_iqr handles a single value");

    float data[1] = {7.0F};
    float iqr = 1.0F;

    ASSERT_EQ_INT((int)fb_stats_iqr(data, 1, &iqr), (int)FB_STATUS_SUCCESS,
                  "fb_stats_iqr single-value status");
    ASSERT_EQ_FLT(iqr, 0.0F, 1e-6F, "fb_stats_iqr single-value result");
}

static void test_fb_stats_iqr_invalid_args(void) {
    TEST_CASE("fb_stats_iqr rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float iqr = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_iqr(NULL, 2, &iqr), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_iqr(data, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_iqr(data, 0, &iqr), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr rejects nonpositive length");
}

int main(void) {
    TEST_SUITE("fb_stats_iqr_basic");
    test_fb_stats_iqr_numeric_case();
    test_fb_stats_iqr_single_value_boundary();
    test_fb_stats_iqr_invalid_args();
    print_test_summary("fb_stats_iqr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}