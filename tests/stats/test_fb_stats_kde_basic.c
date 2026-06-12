#include "fb_stats.h"
#include "test_common.h"

#include <math.h>

static void test_fb_stats_kde_numeric_case(void) {
    TEST_CASE("fb_stats_kde computes Gaussian kernel density estimates");

    float data[2] = {0.0F, 1.0F};
    float eval_points[2] = {0.0F, 1.0F};
    float density[2] = {0.0F, 0.0F};
    float expected = (1.0F + expf(-0.5F)) / sqrtf(4.0F * 3.14159265358979323846F);

    ASSERT_EQ_INT((int)fb_stats_kde(data, 2, 1.0F, 0, eval_points, 2, density),
                  (int)FB_STATUS_SUCCESS, "fb_stats_kde numeric status");
    ASSERT_EQ_FLT(density[0], expected, 1e-5F, "fb_stats_kde first density");
    ASSERT_EQ_FLT(density[1], expected, 1e-5F, "fb_stats_kde second density");
}

static void test_fb_stats_kde_single_sample_boundary(void) {
    TEST_CASE("fb_stats_kde handles a single sample and evaluation point");

    float data[1] = {2.0F};
    float eval_points[1] = {2.0F};
    float density[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_stats_kde(data, 1, 1.0F, 0, eval_points, 1, density),
                  (int)FB_STATUS_SUCCESS, "fb_stats_kde single-sample status");
    ASSERT_EQ_FLT(density[0], 1.0F / sqrtf(2.0F * 3.14159265358979323846F), 1e-5F,
                  "fb_stats_kde single-sample density");
}

static void test_fb_stats_kde_invalid_args(void) {
    TEST_CASE("fb_stats_kde rejects invalid arguments");

    float data[2] = {0.0F, 1.0F};
    float eval_points[2] = {0.0F, 1.0F};
    float density[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_kde(NULL, 2, 1.0F, 0, eval_points, 2, density),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_kde rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_kde(data, 2, 1.0F, 0, NULL, 2, density),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_kde rejects NULL eval points");
    ASSERT_EQ_INT((int)fb_stats_kde(data, 2, 1.0F, 0, eval_points, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_kde rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_kde(data, 0, 1.0F, 0, eval_points, 2, density),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_kde rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_stats_kde(data, 2, 1.0F, 0, eval_points, 0, density),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_kde rejects nonpositive evaluation count");
}

int main(void) {
    TEST_SUITE("fb_stats_kde_basic");
    test_fb_stats_kde_numeric_case();
    test_fb_stats_kde_single_sample_boundary();
    test_fb_stats_kde_invalid_args();
    print_test_summary("fb_stats_kde_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}