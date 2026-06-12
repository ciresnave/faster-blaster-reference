#include "fb_stats.h"
#include "test_common.h"

static void test_fb_ridge_regression_rejects_invalid_args(void) {
    TEST_SUITE("fb_ridge_regression basic");
    TEST_CASE("fb_ridge_regression rejects invalid arguments");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {1.0f, 2.0f};
    float beta[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_ridge_regression(NULL, y, 2, 2, beta, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_ridge_regression rejects null X");
    ASSERT_EQ_INT((int)fb_ridge_regression(X, NULL, 2, 2, beta, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_ridge_regression rejects null y");
    ASSERT_EQ_INT((int)fb_ridge_regression(X, y, 2, 2, NULL, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_ridge_regression rejects null beta");
    ASSERT_EQ_INT((int)fb_ridge_regression(X, y, 0, 2, beta, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_ridge_regression rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_ridge_regression(X, y, 2, 0, beta, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_ridge_regression rejects nonpositive feature count");
}

static void test_fb_ridge_regression_solves_regularized_identity_design(void) {
    TEST_CASE("fb_ridge_regression solves regularized normal equations");

    const float X[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float y[2] = {1.0f, 2.0f};
    float beta[2] = {0.0f, 0.0f};
    fb_status_t status = fb_ridge_regression(X, y, 2, 2, beta, 1.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_ridge_regression status");
    ASSERT_EQ_FLT(beta[0], 0.5f, 1e-6f, "ridge beta0");
    ASSERT_EQ_FLT(beta[1], 1.0f, 1e-6f, "ridge beta1");
}

int main(void) {
    reset_test_stats();
    test_fb_ridge_regression_rejects_invalid_args();
    test_fb_ridge_regression_solves_regularized_identity_design();
    print_test_summary("fb_ridge_regression basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}