#include "fb_stats.h"
#include "test_common.h"

static void test_fb_sgd_linear_fit_converges_on_affine_line(void) {
    TEST_CASE("fb_sgd_linear_fit converges on a simple affine regression problem");

    const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y[4] = {1.0f, 3.0f, 5.0f, 7.0f};
    float coef[1] = {0.0f};
    float intercept = 0.0f;

    ASSERT_EQ_INT((int)fb_sgd_linear_fit(X, y, 4, 1, 2000, 0.05f, 4, coef, &intercept),
                  (int)FB_STATUS_SUCCESS,
                  "fb_sgd_linear_fit status");
    ASSERT_EQ_FLT(coef[0], 2.0f, 1e-1f, "fb_sgd_linear_fit coefficient");
    ASSERT_EQ_FLT(intercept, 1.0f, 1e-1f, "fb_sgd_linear_fit intercept");
}

static void test_fb_sgd_linear_fit_invalid_args(void) {
    TEST_CASE("fb_sgd_linear_fit rejects invalid arguments");

    const float X[1] = {0.0f};
    const float y[1] = {1.0f};
    float coef[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_sgd_linear_fit(X, y, 1, 1, 10, 0.0f, 1, coef, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_sgd_linear_fit rejects nonpositive learning rate and null intercept");
}

int main(void) {
    TEST_SUITE("fb_sgd_linear_fit basic");
    reset_test_stats();

    test_fb_sgd_linear_fit_converges_on_affine_line();
    test_fb_sgd_linear_fit_invalid_args();

    print_test_summary("fb_sgd_linear_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}