#include "fb_stats.h"
#include "test_common.h"

static void test_fb_linear_regression_score_returns_perfect_r_squared(void) {
    TEST_CASE("fb_linear_regression_score returns unit R squared for a perfect fit");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {1.0f, 3.0f, 5.0f};
    const float coef[1] = {2.0f};
    float r_squared = 0.0f;

    fb_status_t status = fb_linear_regression_score(X, y, coef, 1.0f, 3, 1, &r_squared);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_linear_regression_score status");
    ASSERT_EQ_FLT(r_squared, 1.0f, 1e-6f, "fb_linear_regression_score output");
}

static void test_fb_linear_regression_score_invalid_args(void) {
    TEST_CASE("fb_linear_regression_score rejects invalid arguments");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {1.0f, 3.0f, 5.0f};
    const float coef[1] = {2.0f};

    ASSERT_EQ_INT((int)fb_linear_regression_score(X, y, coef, 1.0f, 3, 1, NULL), (int)FB_STATUS_INVALID_ARG, "fb_linear_regression_score rejects null output");
}

int main(void) {
    TEST_SUITE("fb_linear_regression_score basic");
    reset_test_stats();

    test_fb_linear_regression_score_returns_perfect_r_squared();
    test_fb_linear_regression_score_invalid_args();

    print_test_summary("fb_linear_regression_score basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}