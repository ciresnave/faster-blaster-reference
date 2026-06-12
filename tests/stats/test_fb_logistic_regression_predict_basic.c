#include "fb_stats.h"
#include "test_common.h"

static void test_fb_logistic_regression_predict_rejects_invalid_args(void) {
    TEST_SUITE("fb_logistic_regression_predict basic");
    TEST_CASE("fb_logistic_regression_predict rejects invalid arguments");

    {
        const float X[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        const float coef[2] = {2.0f, 2.0f};
        int predictions[2] = {0, 0};

        ASSERT_EQ_INT((int)fb_logistic_regression_predict(NULL, coef, -1.0f, 2, 2, predictions),
                      (int)FB_STATUS_INVALID_ARG, "null X");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict(X, NULL, -1.0f, 2, 2, predictions),
                      (int)FB_STATUS_INVALID_ARG, "null coef");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict(X, coef, -1.0f, 2, 2, NULL),
                      (int)FB_STATUS_INVALID_ARG, "null predictions");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict(X, coef, -1.0f, 0, 2, predictions),
                      (int)FB_STATUS_INVALID_ARG, "nonpositive sample count");
        ASSERT_EQ_INT((int)fb_logistic_regression_predict(X, coef, -1.0f, 2, 0, predictions),
                      (int)FB_STATUS_INVALID_ARG, "nonpositive feature count");
    }
}

static void test_fb_logistic_regression_predict_thresholds_probabilities(void) {
    TEST_CASE("fb_logistic_regression_predict thresholds probabilities at 0.5");

    {
        const float X[4] = {0.0f, 0.0f, 1.0f, 1.0f};
        const float coef[2] = {2.0f, 2.0f};
        int predictions[2] = {-1, -1};
        fb_status_t status = fb_logistic_regression_predict(X, coef, -1.0f, 2, 2, predictions);

        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "status");
        ASSERT_EQ_INT(predictions[0], 0, "origin classified negative");
        ASSERT_EQ_INT(predictions[1], 1, "positive point classified positive");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_logistic_regression_predict_rejects_invalid_args();
    test_fb_logistic_regression_predict_thresholds_probabilities();
    print_test_summary("fb_logistic_regression_predict");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}