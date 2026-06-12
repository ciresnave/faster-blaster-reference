#include <math.h>

#include "fb_stats.h"
#include "test_common.h"

static float logistic_sigmoid(float x) {
    return 1.0f / (1.0f + expf(-x));
}

static void test_fb_logistic_regression_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_logistic_regression_fit basic");
    TEST_CASE("fb_logistic_regression_fit rejects invalid arguments");

    {
        const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
        const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        float coef[1] = {0.0f};
        float intercept = 0.0f;

        ASSERT_EQ_INT((int)fb_logistic_regression_fit(NULL, y, 4, 1, 100, coef, &intercept),
                      (int)FB_STATUS_INVALID_ARG, "null X");
        ASSERT_EQ_INT((int)fb_logistic_regression_fit(X, NULL, 4, 1, 100, coef, &intercept),
                      (int)FB_STATUS_INVALID_ARG, "null y");
        ASSERT_EQ_INT((int)fb_logistic_regression_fit(X, y, 4, 1, 100, NULL, &intercept),
                      (int)FB_STATUS_INVALID_ARG, "null coef");
        ASSERT_EQ_INT((int)fb_logistic_regression_fit(X, y, 4, 1, 100, coef, NULL),
                      (int)FB_STATUS_INVALID_ARG, "null intercept");
        ASSERT_EQ_INT((int)fb_logistic_regression_fit(X, y, 4, 1, 0, coef, &intercept),
                      (int)FB_STATUS_INVALID_ARG, "nonpositive max_iter");
    }
}

static void test_fb_logistic_regression_fit_learns_separating_parameters(void) {
    TEST_CASE("fb_logistic_regression_fit learns separating parameters");

    {
        const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
        const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        float coef[1] = {0.0f};
        float intercept = 0.0f;
        fb_status_t status = fb_logistic_regression_fit(X, y, 4, 1, 2000, coef, &intercept);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "status");
        ASSERT_TRUE(coef[0] > 0.0f, "coefficient should be positive");
        ASSERT_TRUE(logistic_sigmoid(intercept + coef[0] * X[0]) < 0.5f,
                    "first sample should remain on the negative side");
        ASSERT_TRUE(logistic_sigmoid(intercept + coef[0] * X[3]) > 0.5f,
                    "last sample should remain on the positive side");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_logistic_regression_fit_rejects_invalid_args();
    test_fb_logistic_regression_fit_learns_separating_parameters();
    print_test_summary("fb_logistic_regression_fit");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}