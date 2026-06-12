#include "fb_stats.h"
#include "test_common.h"

static void test_fb_ridge_regression_fit_matches_ols_when_alpha_zero(void) {
    TEST_CASE("fb_ridge_regression_fit matches ordinary least squares when alpha is zero");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {1.0f, 3.0f, 5.0f};
    float coef[1] = {0.0f};
    float intercept = 0.0f;

    fb_status_t status = fb_ridge_regression_fit(X, y, 3, 1, 0.0f, coef, &intercept);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_ridge_regression_fit status");
    ASSERT_EQ_FLT(coef[0], 2.0f, 1e-6f, "fb_ridge_regression_fit coefficient");
    ASSERT_EQ_FLT(intercept, 1.0f, 1e-6f, "fb_ridge_regression_fit intercept");
}

static void test_fb_ridge_regression_fit_invalid_args(void) {
    TEST_CASE("fb_ridge_regression_fit rejects invalid arguments");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {1.0f, 3.0f, 5.0f};
    float intercept = 0.0f;

    ASSERT_EQ_INT((int)fb_ridge_regression_fit(X, y, 3, 1, 0.0f, NULL, &intercept), (int)FB_STATUS_INVALID_ARG, "fb_ridge_regression_fit rejects null coefficients");
}

int main(void) {
    TEST_SUITE("fb_ridge_regression_fit basic");
    reset_test_stats();

    test_fb_ridge_regression_fit_matches_ols_when_alpha_zero();
    test_fb_ridge_regression_fit_invalid_args();

    print_test_summary("fb_ridge_regression_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}