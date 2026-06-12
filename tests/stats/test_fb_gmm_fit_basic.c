#include "fb_stats.h"
#include "test_common.h"

static void test_fb_gmm_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_gmm_fit basic");
    TEST_CASE("fb_gmm_fit rejects invalid arguments");

    const float data[12] = {0.0f, 0.0f, 0.1f, 0.0f, 0.0f, 0.1f, 5.0f, 5.0f, 5.1f, 5.0f, 5.0f, 5.1f};
    float weights[2] = {0.0f, 0.0f};
    float means[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float variances[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_gmm_fit(NULL, 6, 2, 2, 20, 1e-4f, weights, means, variances),
                  (int)FB_STATUS_INVALID_ARG, "fb_gmm_fit rejects null data");
    ASSERT_EQ_INT((int)fb_gmm_fit(data, 6, 2, 2, 20, 1e-4f, NULL, means, variances),
                  (int)FB_STATUS_INVALID_ARG, "fb_gmm_fit rejects null weights");
    ASSERT_EQ_INT((int)fb_gmm_fit(data, 0, 2, 2, 20, 1e-4f, weights, means, variances),
                  (int)FB_STATUS_INVALID_ARG, "fb_gmm_fit rejects nonpositive sample count");
}

static void test_fb_gmm_fit_learns_two_cluster_mixture(void) {
    TEST_CASE("fb_gmm_fit learns a normalized two-cluster mixture");

    const float data[12] = {0.0f, 0.0f, 0.1f, 0.0f, 0.0f, 0.1f, 5.0f, 5.0f, 5.1f, 5.0f, 5.0f, 5.1f};
    float weights[2] = {0.0f, 0.0f};
    float means[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float variances[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float low0, low1, high0, high1;

    ASSERT_EQ_INT((int)fb_gmm_fit(data, 6, 2, 2, 20, 1e-4f, weights, means, variances),
                  (int)FB_STATUS_SUCCESS, "fb_gmm_fit status");
    ASSERT_TRUE(fabsf((weights[0] + weights[1]) - 1.0f) < 1e-4f, "fb_gmm_fit weights sum to one");
    ASSERT_TRUE(weights[0] > 0.0f && weights[1] > 0.0f, "fb_gmm_fit weights are positive");
    low0 = means[0] < means[2] ? means[0] : means[2];
    low1 = means[0] < means[2] ? means[1] : means[3];
    high0 = means[0] < means[2] ? means[2] : means[0];
    high1 = means[0] < means[2] ? means[3] : means[1];
    ASSERT_TRUE(low0 < 1.0f && low1 < 1.0f, "fb_gmm_fit low cluster mean near origin");
    ASSERT_TRUE(high0 > 4.0f && high1 > 4.0f, "fb_gmm_fit high cluster mean near five");
    ASSERT_TRUE(variances[0] > 0.0f && variances[1] > 0.0f && variances[2] > 0.0f && variances[3] > 0.0f,
                "fb_gmm_fit variances are positive");
}

int main(void) {
    reset_test_stats();
    test_fb_gmm_fit_rejects_invalid_args();
    test_fb_gmm_fit_learns_two_cluster_mixture();
    print_test_summary("fb_gmm_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}