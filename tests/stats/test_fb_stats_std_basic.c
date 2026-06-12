#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_std_numeric_case(void) {
    TEST_CASE("fb_stats_std computes sample standard deviation");

    float data[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float std_dev = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_std(data, 5, 3.0F, &std_dev), (int)FB_STATUS_SUCCESS, "fb_stats_std numeric status");
    ASSERT_EQ_FLT(std_dev, 1.58113883F, 1e-5F, "fb_stats_std numeric result");
}

static void test_fb_stats_std_boundary_cases(void) {
    TEST_CASE("fb_stats_std handles degenerate inputs");

    float singleton[1] = {9.0F};
    float repeated[3] = {4.0F, 4.0F, 4.0F};
    float std_dev = -1.0F;

    ASSERT_EQ_INT((int)fb_stats_std(singleton, 1, 9.0F, &std_dev), (int)FB_STATUS_SUCCESS,
                  "fb_stats_std singleton status");
    ASSERT_EQ_FLT(std_dev, 0.0F, 1e-6F, "fb_stats_std singleton result");

    ASSERT_EQ_INT((int)fb_stats_std(repeated, 3, 4.0F, &std_dev), (int)FB_STATUS_SUCCESS,
                  "fb_stats_std repeated status");
    ASSERT_EQ_FLT(std_dev, 0.0F, 1e-6F, "fb_stats_std repeated result");
}

static void test_fb_stats_std_invalid_args(void) {
    TEST_CASE("fb_stats_std rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float std_dev = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_std(NULL, 2, 1.5F, &std_dev), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_std rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_std(data, 0, 1.5F, &std_dev), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_std rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_std(data, 2, 1.5F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_std rejects NULL result");
}

int main(void) {
    TEST_SUITE("fb_stats_std_basic");
    test_fb_stats_std_numeric_case();
    test_fb_stats_std_boundary_cases();
    test_fb_stats_std_invalid_args();
    print_test_summary("fb_stats_std_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
