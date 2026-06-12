#include <math.h>

#include "fb_stats.h"
#include "test_common.h"

static void test_fb_logistic_regression_predict_proba_rejects_invalid_args(void) {
    TEST_SUITE("fb_logistic_regression_predict_proba basic");
    TEST_CASE("fb_logistic_regression_predict_proba rejects invalid arguments");

    {
        const float X[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        const float coef[2] = {2.0f, 2.0f};
        float probabilities[2] = {0.0f, 0.0f};

        ASSERT_EQ_INT((int)fb_logistic_regression_predict_proba(NULL, coef, -1.0f, 2, 2, probabilities),
                      (int)FB_STATUS_INVALID_ARG, "null X");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict_proba(X, NULL, -1.0f, 2, 2, probabilities),
                      (int)FB_STATUS_INVALID_ARG, "null coef");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict_proba(X, coef, -1.0f, 2, 2, NULL),
                      (int)FB_STATUS_INVALID_ARG, "null probabilities");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict_proba(X, coef, -1.0f, 0, 2, probabilities),
                      (int)FB_STATUS_INVALID_ARG, "nonpositive sample count");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict_proba(X, coef, -1.0f, 2, 0, probabilities),
                      (int)FB_STATUS_INVALID_ARG, "nonpositive feature count");
    }
}

static void test_fb_logistic_regression_predict_proba_matches_sigmoid_output(void) {
    TEST_CASE("fb_logistic_regression_predict_proba matches sigmoid output");

    {
        const float X[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        const float coef[2] = {2.0f, 2.0f};
        float probabilities[2] = {0.0f, 0.0f};
        fb_status_t status = fb_logistic_regression_predict_proba(X, coef, -1.0f, 2, 2, probabilities);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "status");
        ASSERT_EQ_FLT(probabilities[0], 1.0f / (1.0f + expf(1.0f)), 1e-6f, "probability for origin");
        ASSERT_EQ_FLT(probabilities[1], 1.0f / (1.0f + expf(-3.0f)), 1e-6f, "probability for positive point");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_logistic_regression_predict_proba_rejects_invalid_args();
    test_fb_logistic_regression_predict_proba_matches_sigmoid_output();
    print_test_summary("fb_logistic_regression_predict_proba");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}