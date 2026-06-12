#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_quartiles_numeric_case(void) {
    TEST_CASE("fb_stats_quartiles computes quartiles via quantile interpolation");

    float data[4] = {4.0F, 1.0F, 3.0F, 2.0F};
    float q1 = 0.0F;
    float q2 = 0.0F;
    float q3 = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_quartiles(data, 4, &q1, &q2, &q3), (int)FB_STATUS_SUCCESS,
                  "fb_stats_quartiles numeric status");
    ASSERT_EQ_FLT(q1, 1.75F, 1e-6F, "fb_stats_quartiles q1");
    ASSERT_EQ_FLT(q2, 2.5F, 1e-6F, "fb_stats_quartiles q2");
    ASSERT_EQ_FLT(q3, 3.25F, 1e-6F, "fb_stats_quartiles q3");
}

static void test_fb_stats_quartiles_single_value_boundary(void) {
    TEST_CASE("fb_stats_quartiles handles a single value");

    float data[1] = {8.0F};
    float q1 = 0.0F;
    float q2 = 0.0F;
    float q3 = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_quartiles(data, 1, &q1, &q2, &q3), (int)FB_STATUS_SUCCESS,
                  "fb_stats_quartiles single-value status");
    ASSERT_EQ_FLT(q1, 8.0F, 1e-6F, "fb_stats_quartiles single-value q1");
    ASSERT_EQ_FLT(q2, 8.0F, 1e-6F, "fb_stats_quartiles single-value q2");
    ASSERT_EQ_FLT(q3, 8.0F, 1e-6F, "fb_stats_quartiles single-value q3");
}

static void test_fb_stats_quartiles_invalid_args(void) {
    TEST_CASE("fb_stats_quartiles rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float q1 = 0.0F;
    float q2 = 0.0F;
    float q3 = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_quartiles(NULL, 2, &q1, &q2, &q3), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quartiles rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_quartiles(data, 2, NULL, &q2, &q3), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quartiles rejects NULL q1");
    ASSERT_EQ_INT((int)fb_stats_quartiles(data, 2, &q1, NULL, &q3), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quartiles rejects NULL q2");
    ASSERT_EQ_INT((int)fb_stats_quartiles(data, 2, &q1, &q2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quartiles rejects NULL q3");
    ASSERT_EQ_INT((int)fb_stats_quartiles(data, 0, &q1, &q2, &q3), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_quartiles rejects nonpositive length");
}

int main(void) {
    TEST_SUITE("fb_stats_quartiles_basic");
    test_fb_stats_quartiles_numeric_case();
    test_fb_stats_quartiles_single_value_boundary();
    test_fb_stats_quartiles_invalid_args();
    print_test_summary("fb_stats_quartiles_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}