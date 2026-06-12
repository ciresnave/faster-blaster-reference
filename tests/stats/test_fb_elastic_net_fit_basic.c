#include "fb_stats.h"
#include "test_common.h"

static void test_fb_elastic_net_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_elastic_net_fit basic");
    TEST_CASE("fb_elastic_net_fit rejects invalid arguments");

    const float X[6] = {1.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f};
    const float y[3] = {2.0f, -1.0f, 0.5f};
    float coef[2] = {0.0f, 0.0f};
    float intercept = 0.0f;

    ASSERT_EQ_INT((int)fb_elastic_net_fit(NULL, y, 3, 2, 0.4f, 0.25f, coef, &intercept),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_fit rejects null X");
    ASSERT_EQ_INT((int)fb_elastic_net_fit(X, NULL, 3, 2, 0.4f, 0.25f, coef, &intercept),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_fit rejects null y");
    ASSERT_EQ_INT((int)fb_elastic_net_fit(X, y, 3, 2, 0.4f, 0.25f, NULL, &intercept),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_fit rejects null coef");
    ASSERT_EQ_INT((int)fb_elastic_net_fit(X, y, 3, 2, 0.4f, 0.25f, coef, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_fit rejects null intercept");
    ASSERT_EQ_INT((int)fb_elastic_net_fit(X, y, 0, 2, 0.4f, 0.25f, coef, &intercept),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_fit rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_elastic_net_fit(X, y, 3, 0, 0.4f, 0.25f, coef, &intercept),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_elastic_net_fit rejects nonpositive feature count");
}

static void test_fb_elastic_net_fit_matches_augmented_elastic_net_regression(void) {
    TEST_CASE("fb_elastic_net_fit matches elastic_net_regression on an intercept-augmented design");

    const float X[6] = {
        1.0f, 0.0f,
        0.0f, 1.0f,
        1.0f, 1.0f
    };
    const float y[3] = {2.0f, -1.0f, 0.5f};
    const float alpha = 0.4f;
    const float l1_ratio = 0.25f;
    const float X_aug[9] = {
        1.0f, 0.0f, 1.0f,
        0.0f, 1.0f, 1.0f,
        1.0f, 1.0f, 1.0f
    };
    float coef[2] = {0.0f, 0.0f};
    float intercept = 0.0f;
    float beta_aug[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_elastic_net_regression(X_aug, y, 3, 3, beta_aug,
                                                 alpha * l1_ratio,
                                                 alpha * (1.0f - l1_ratio),
                                                 100),
                  (int)FB_STATUS_SUCCESS,
                  "fb_elastic_net_regression reference status");
    ASSERT_EQ_INT((int)fb_elastic_net_fit(X, y, 3, 2, alpha, l1_ratio, coef, &intercept),
                  (int)FB_STATUS_SUCCESS,
                  "fb_elastic_net_fit status");

    ASSERT_EQ_FLT(coef[0], beta_aug[0], 1e-5f, "fb_elastic_net_fit coef[0]");
    ASSERT_EQ_FLT(coef[1], beta_aug[1], 1e-5f, "fb_elastic_net_fit coef[1]");
    ASSERT_EQ_FLT(intercept, beta_aug[2], 1e-5f, "fb_elastic_net_fit intercept");
}

int main(void) {
    reset_test_stats();
    test_fb_elastic_net_fit_rejects_invalid_args();
    test_fb_elastic_net_fit_matches_augmented_elastic_net_regression();
    print_test_summary("fb_elastic_net_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}