#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_modified_zscore_numeric_case(void) {
    TEST_CASE("fb_stats_modified_zscore computes robust z-scores");

    float data[4] = {1.0F, 2.0F, 3.0F, 100.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float expected[4] = {
        -1.01173463F,
        -0.33724487F,
         0.33724487F,
        65.76274872F
    };

    ASSERT_EQ_INT((int)fb_stats_modified_zscore(data, 4, output), (int)FB_STATUS_SUCCESS,
                  "fb_stats_modified_zscore numeric status");
    ASSERT_EQ_FLT(output[0], expected[0], 1e-5F, "fb_stats_modified_zscore first value");
    ASSERT_EQ_FLT(output[1], expected[1], 1e-5F, "fb_stats_modified_zscore second value");
    ASSERT_EQ_FLT(output[2], expected[2], 1e-5F, "fb_stats_modified_zscore third value");
    ASSERT_EQ_FLT(output[3], expected[3], 1e-4F, "fb_stats_modified_zscore outlier value");
}

static void test_fb_stats_modified_zscore_zero_mad_boundary(void) {
    TEST_CASE("fb_stats_modified_zscore returns zeros when MAD is zero");

    float data[3] = {4.0F, 4.0F, 4.0F};
    float output[3] = {1.0F, 1.0F, 1.0F};

    ASSERT_EQ_INT((int)fb_stats_modified_zscore(data, 3, output), (int)FB_STATUS_SUCCESS,
                  "fb_stats_modified_zscore zero-MAD status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_stats_modified_zscore zero-MAD first value");
    ASSERT_EQ_FLT(output[1], 0.0F, 1e-6F, "fb_stats_modified_zscore zero-MAD second value");
    ASSERT_EQ_FLT(output[2], 0.0F, 1e-6F, "fb_stats_modified_zscore zero-MAD third value");
}

static void test_fb_stats_modified_zscore_invalid_args(void) {
    TEST_CASE("fb_stats_modified_zscore rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float output[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_modified_zscore(NULL, 2, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_modified_zscore rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_modified_zscore(data, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_modified_zscore rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_modified_zscore(data, 0, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_modified_zscore rejects nonpositive length");
}

int main(void) {
    TEST_SUITE("fb_stats_modified_zscore_basic");
    test_fb_stats_modified_zscore_numeric_case();
    test_fb_stats_modified_zscore_zero_mad_boundary();
    test_fb_stats_modified_zscore_invalid_args();
    print_test_summary("fb_stats_modified_zscore_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
