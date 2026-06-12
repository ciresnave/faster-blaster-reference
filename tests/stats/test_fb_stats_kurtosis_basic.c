#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_kurtosis_numeric_case(void) {
    TEST_CASE("fb_stats_kurtosis computes excess kurtosis");

    float data[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float kurtosis = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_kurtosis(data, 5, 3.0F, 2.0F, &kurtosis), (int)FB_STATUS_SUCCESS,
                  "fb_stats_kurtosis numeric status");
    ASSERT_EQ_FLT(kurtosis, -1.3F, 1e-5F, "fb_stats_kurtosis numeric result");
}

static void test_fb_stats_kurtosis_zero_variance_boundary(void) {
    TEST_CASE("fb_stats_kurtosis returns zero for zero variance");

    float data[4] = {4.0F, 4.0F, 4.0F, 4.0F};
    float kurtosis = 1.0F;

    ASSERT_EQ_INT((int)fb_stats_kurtosis(data, 4, 4.0F, 0.0F, &kurtosis), (int)FB_STATUS_SUCCESS,
                  "fb_stats_kurtosis zero-variance status");
    ASSERT_EQ_FLT(kurtosis, 0.0F, 1e-6F, "fb_stats_kurtosis zero-variance result");
}

static void test_fb_stats_kurtosis_invalid_args(void) {
    TEST_CASE("fb_stats_kurtosis rejects invalid arguments");

    float data[3] = {1.0F, 2.0F, 3.0F};
    float kurtosis = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_kurtosis(NULL, 4, 1.0F, 1.0F, &kurtosis), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_kurtosis rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_kurtosis(data, 3, 2.0F, 2.0F, &kurtosis), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_kurtosis rejects too few samples");
    ASSERT_EQ_INT((int)fb_stats_kurtosis(data, 4, 1.0F, 1.0F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_kurtosis rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_kurtosis_basic");
    test_fb_stats_kurtosis_numeric_case();
    test_fb_stats_kurtosis_zero_variance_boundary();
    test_fb_stats_kurtosis_invalid_args();
    print_test_summary("fb_stats_kurtosis_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}