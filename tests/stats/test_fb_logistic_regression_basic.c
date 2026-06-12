#include <math.h>

#include "fb_stats.h"
#include "test_common.h"

static float logistic_sigmoid(float x) {
    return 1.0f / (1.0f + expf(-x));
}

static void test_fb_logistic_regression_rejects_invalid_args(void) {
    TEST_SUITE("fb_logistic_regression basic");
    TEST_CASE("fb_logistic_regression rejects invalid arguments");

    {
        const float X[4] = {-2.0f, -1.0f, 1.0f, 2.0f};
        const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        float beta[1] = {0.0f};

        ASSERT_EQ_INT((int)fb_logistic_regression(NULL, y, 4, 1, beta, 0.0f, 10), (int)FB_STATUS_INVALID_ARG,
                      "null X");
        ASSERT_EQ_INT((int)fb_logistic_regression(X, NULL, 4, 1, beta, 0.0f, 10), (int)FB_STATUS_INVALID_ARG,
                      "null y");
        ASSERT_EQ_INT((int)fb_logistic_regression(X, y, 4, 1, NULL, 0.0f, 10), (int)FB_STATUS_INVALID_ARG,
                      "null beta");
        ASSERT_EQ_INT((int)fb_logistic_regression(X, y, 0, 1, beta, 0.0f, 10), (int)FB_STATUS_INVALID_ARG,
                      "nonpositive sample count");
        ASSERT_EQ_INT((int)fb_logistic_regression(X, y, 4, 0, beta, 0.0f, 10), (int)FB_STATUS_INVALID_ARG,
                      "nonpositive feature count");
    }
}

static void test_fb_logistic_regression_learns_a_positive_separator(void) {
    TEST_CASE("fb_logistic_regression learns a positive separating weight");

    {
        const float X[4] = {-2.0f, -1.0f, 1.0f, 2.0f};
        const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        float beta[1] = {0.0f};
        fb_status_t status = fb_logistic_regression(X, y, 4, 1, beta, 0.0f, 3000);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "status");
        ASSERT_TRUE(beta[0] > 0.5f, "learned weight should be positive");
        ASSERT_TRUE(logistic_sigmoid(beta[0] * X[0]) < 0.5f, "negative sample probability below threshold");
        ASSERT_TRUE(logistic_sigmoid(beta[0] * X[3]) > 0.5f, "positive sample probability above threshold");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_logistic_regression_rejects_invalid_args();
    test_fb_logistic_regression_learns_a_positive_separator();
    print_test_summary("fb_logistic_regression");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}