#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_covariance_matrix_numeric_case(void) {
    TEST_CASE("fb_stats_covariance_matrix computes a symmetric covariance matrix");

    float data[6] = {
        1.0F, 2.0F,
        2.0F, 4.0F,
        3.0F, 6.0F
    };
    float covariance[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_covariance_matrix(data, 3, 2, covariance),
                  (int)FB_STATUS_SUCCESS, "fb_stats_covariance_matrix numeric status");
    ASSERT_EQ_FLT(covariance[0], 1.0F, 1e-5F, "fb_stats_covariance_matrix (0,0)");
    ASSERT_EQ_FLT(covariance[1], 2.0F, 1e-5F, "fb_stats_covariance_matrix (0,1)");
    ASSERT_EQ_FLT(covariance[2], 2.0F, 1e-5F, "fb_stats_covariance_matrix (1,0)");
    ASSERT_EQ_FLT(covariance[3], 4.0F, 1e-5F, "fb_stats_covariance_matrix (1,1)");
}

static void test_fb_stats_covariance_matrix_single_feature_boundary(void) {
    TEST_CASE("fb_stats_covariance_matrix handles a single feature");

    float data[3] = {1.0F, 2.0F, 3.0F};
    float covariance[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_stats_covariance_matrix(data, 3, 1, covariance),
                  (int)FB_STATUS_SUCCESS, "fb_stats_covariance_matrix single-feature status");
    ASSERT_EQ_FLT(covariance[0], 1.0F, 1e-5F, "fb_stats_covariance_matrix single-feature value");
}

static void test_fb_stats_covariance_matrix_invalid_args(void) {
    TEST_CASE("fb_stats_covariance_matrix rejects invalid arguments");

    float data[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float covariance[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_covariance_matrix(NULL, 2, 2, covariance),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_covariance_matrix rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_covariance_matrix(data, 2, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_covariance_matrix rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_covariance_matrix(data, 1, 2, covariance),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_covariance_matrix rejects too few samples");
    ASSERT_EQ_INT((int)fb_stats_covariance_matrix(data, 2, 0, covariance),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_covariance_matrix rejects nonpositive features");
}

int main(void) {
    TEST_SUITE("fb_stats_covariance_matrix_basic");
    test_fb_stats_covariance_matrix_numeric_case();
    test_fb_stats_covariance_matrix_single_feature_boundary();
    test_fb_stats_covariance_matrix_invalid_args();
    print_test_summary("fb_stats_covariance_matrix_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
