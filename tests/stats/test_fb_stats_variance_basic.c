#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_variance_numeric_case(void) {
    TEST_CASE("fb_stats_variance computes sample variance");

    float data[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float variance = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_variance(data, 5, 3.0F, &variance), (int)FB_STATUS_SUCCESS,
                  "fb_stats_variance numeric status");
    ASSERT_EQ_FLT(variance, 2.5F, 1e-5F, "fb_stats_variance numeric result");
}

static void test_fb_stats_variance_boundary_cases(void) {
    TEST_CASE("fb_stats_variance handles degenerate inputs");

    float singleton[1] = {9.0F};
    float repeated[4] = {2.5F, 2.5F, 2.5F, 2.5F};
    float variance = -1.0F;

    ASSERT_EQ_INT((int)fb_stats_variance(singleton, 1, 9.0F, &variance), (int)FB_STATUS_SUCCESS,
                  "fb_stats_variance singleton status");
    ASSERT_EQ_FLT(variance, 0.0F, 1e-6F, "fb_stats_variance singleton result");

    ASSERT_EQ_INT((int)fb_stats_variance(repeated, 4, 2.5F, &variance), (int)FB_STATUS_SUCCESS,
                  "fb_stats_variance repeated status");
    ASSERT_EQ_FLT(variance, 0.0F, 1e-6F, "fb_stats_variance repeated result");
}

static void test_fb_stats_variance_invalid_args(void) {
    TEST_CASE("fb_stats_variance rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float variance = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_variance(NULL, 2, 1.5F, &variance), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_variance rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_variance(data, 0, 1.5F, &variance), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_variance rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_variance(data, 2, 1.5F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_variance rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_variance_basic");
    test_fb_stats_variance_numeric_case();
    test_fb_stats_variance_boundary_cases();
    test_fb_stats_variance_invalid_args();
    print_test_summary("fb_stats_variance_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
