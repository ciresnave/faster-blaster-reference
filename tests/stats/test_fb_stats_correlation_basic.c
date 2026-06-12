#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_correlation_numeric_case(void) {
    TEST_CASE("fb_stats_correlation computes perfect positive correlation");

    float x[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {2.0F, 4.0F, 6.0F};
    float correlation = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_correlation(x, y, 3, &correlation), (int)FB_STATUS_SUCCESS,
                  "fb_stats_correlation numeric status");
    ASSERT_EQ_FLT(correlation, 1.0F, 1e-6F, "fb_stats_correlation numeric result");
}

static void test_fb_stats_correlation_zero_variance_boundary(void) {
    TEST_CASE("fb_stats_correlation returns zero when one input is constant");

    float x[3] = {5.0F, 5.0F, 5.0F};
    float y[3] = {1.0F, 2.0F, 3.0F};
    float correlation = 1.0F;

    ASSERT_EQ_INT((int)fb_stats_correlation(x, y, 3, &correlation), (int)FB_STATUS_SUCCESS,
                  "fb_stats_correlation zero-variance status");
    ASSERT_EQ_FLT(correlation, 0.0F, 1e-6F, "fb_stats_correlation zero-variance result");
}

static void test_fb_stats_correlation_invalid_args(void) {
    TEST_CASE("fb_stats_correlation rejects invalid arguments");

    float x[2] = {1.0F, 2.0F};
    float y[2] = {3.0F, 4.0F};
    float correlation = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_correlation(NULL, y, 2, &correlation), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_correlation rejects NULL x");
    ASSERT_EQ_INT((int)fb_stats_correlation(x, NULL, 2, &correlation), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_correlation rejects NULL y");
    ASSERT_EQ_INT((int)fb_stats_correlation(x, y, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_correlation rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_correlation(x, y, 1, &correlation), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_correlation rejects too few samples");
}

int main(void) {
    TEST_SUITE("fb_stats_correlation_basic");
    test_fb_stats_correlation_numeric_case();
    test_fb_stats_correlation_zero_variance_boundary();
    test_fb_stats_correlation_invalid_args();
    print_test_summary("fb_stats_correlation_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}