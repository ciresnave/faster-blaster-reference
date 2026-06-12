#include "fb_stats.h"
#include "test_common.h"

static void test_fb_linear_regression_fit_recovers_affine_line(void) {
    TEST_CASE("fb_linear_regression_fit recovers a simple affine line");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {1.0f, 3.0f, 5.0f};
    float coef[1] = {0.0f};
    float intercept = 0.0f;

    fb_status_t status = fb_linear_regression_fit(X, y, 3, 1, coef, &intercept);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_linear_regression_fit status");
    ASSERT_EQ_FLT(coef[0], 2.0f, 1e-6f, "fb_linear_regression_fit coefficient");
    ASSERT_EQ_FLT(intercept, 1.0f, 1e-6f, "fb_linear_regression_fit intercept");
}

static void test_fb_linear_regression_fit_invalid_args(void) {
    TEST_CASE("fb_linear_regression_fit rejects invalid arguments");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {1.0f, 3.0f, 5.0f};
    float coef[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_linear_regression_fit(X, y, 3, 1, coef, NULL), (int)FB_STATUS_INVALID_ARG, "fb_linear_regression_fit rejects null intercept");
}

int main(void) {
    TEST_SUITE("fb_linear_regression_fit basic");
    reset_test_stats();

    test_fb_linear_regression_fit_recovers_affine_line();
    test_fb_linear_regression_fit_invalid_args();

    print_test_summary("fb_linear_regression_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}