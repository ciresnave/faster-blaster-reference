#include "fb_stats.h"
#include "test_common.h"

static void test_fb_linear_regression_solves_affine_normal_equations(void) {
    TEST_CASE("fb_linear_regression solves the normal equations for an affine line");

    const float X[6] = {
        0.0f, 1.0f,
        1.0f, 1.0f,
        2.0f, 1.0f
    };
    const float y[3] = {1.0f, 3.0f, 5.0f};
    float beta[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_linear_regression(X, y, 3, 2, beta),
                  (int)FB_STATUS_SUCCESS,
                  "fb_linear_regression status");
    ASSERT_EQ_FLT(beta[0], 2.0f, 1e-6f, "fb_linear_regression slope");
    ASSERT_EQ_FLT(beta[1], 1.0f, 1e-6f, "fb_linear_regression intercept column");
}

static void test_fb_linear_regression_invalid_args(void) {
    TEST_CASE("fb_linear_regression rejects invalid arguments");

    const float X[2] = {1.0f, 1.0f};
    const float y[1] = {2.0f};

    ASSERT_EQ_INT((int)fb_linear_regression(X, y, 1, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_linear_regression rejects null beta");
}

int main(void) {
    TEST_SUITE("fb_linear_regression basic");
    reset_test_stats();

    test_fb_linear_regression_solves_affine_normal_equations();
    test_fb_linear_regression_invalid_args();

    print_test_summary("fb_linear_regression basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}