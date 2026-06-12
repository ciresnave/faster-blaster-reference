#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_correlation_matrix_numeric_case(void) {
    TEST_CASE("fb_stats_correlation_matrix computes a unit correlation matrix for scaled features");

    float data[6] = {
        1.0F, 2.0F,
        2.0F, 4.0F,
        3.0F, 6.0F
    };
    float correlation[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_correlation_matrix(data, 3, 2, correlation),
                  (int)FB_STATUS_SUCCESS, "fb_stats_correlation_matrix numeric status");
    ASSERT_EQ_FLT(correlation[0], 1.0F, 1e-5F, "fb_stats_correlation_matrix (0,0)");
    ASSERT_EQ_FLT(correlation[1], 1.0F, 1e-5F, "fb_stats_correlation_matrix (0,1)");
    ASSERT_EQ_FLT(correlation[2], 1.0F, 1e-5F, "fb_stats_correlation_matrix (1,0)");
    ASSERT_EQ_FLT(correlation[3], 1.0F, 1e-5F, "fb_stats_correlation_matrix (1,1)");
}

static void test_fb_stats_correlation_matrix_zero_variance_boundary(void) {
    TEST_CASE("fb_stats_correlation_matrix handles constant features");

    float data[6] = {
        2.0F, 2.0F,
        2.0F, 2.0F,
        2.0F, 2.0F
    };
    float correlation[4] = {1.0F, 1.0F, 1.0F, 1.0F};

    ASSERT_EQ_INT((int)fb_stats_correlation_matrix(data, 3, 2, correlation),
                  (int)FB_STATUS_SUCCESS, "fb_stats_correlation_matrix constant-feature status");
    ASSERT_EQ_FLT(correlation[0], 0.0F, 1e-6F, "fb_stats_correlation_matrix constant (0,0)");
    ASSERT_EQ_FLT(correlation[1], 0.0F, 1e-6F, "fb_stats_correlation_matrix constant (0,1)");
    ASSERT_EQ_FLT(correlation[2], 0.0F, 1e-6F, "fb_stats_correlation_matrix constant (1,0)");
    ASSERT_EQ_FLT(correlation[3], 0.0F, 1e-6F, "fb_stats_correlation_matrix constant (1,1)");
}

static void test_fb_stats_correlation_matrix_invalid_args(void) {
    TEST_CASE("fb_stats_correlation_matrix rejects invalid arguments");

    float data[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float correlation[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_correlation_matrix(NULL, 2, 2, correlation),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_correlation_matrix rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_correlation_matrix(data, 2, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_correlation_matrix rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_correlation_matrix(data, 1, 2, correlation),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_correlation_matrix rejects too few samples");
    ASSERT_EQ_INT((int)fb_stats_correlation_matrix(data, 2, 0, correlation),
                  (int)FB_STATUS_INVALID_ARG, "fb_stats_correlation_matrix rejects nonpositive features");
}

int main(void) {
    TEST_SUITE("fb_stats_correlation_matrix_basic");
    test_fb_stats_correlation_matrix_numeric_case();
    test_fb_stats_correlation_matrix_zero_variance_boundary();
    test_fb_stats_correlation_matrix_invalid_args();
    print_test_summary("fb_stats_correlation_matrix_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
