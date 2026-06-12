#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_linear_regression_predict_evaluates_affine_line(void) {
    TEST_CASE("fb_linear_regression_predict evaluates a fitted affine line");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float coef[1] = {2.0f};
    const float expected[3] = {1.0f, 3.0f, 5.0f};
    float predictions[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_linear_regression_predict(X, coef, 1.0f, 3, 1, predictions);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_linear_regression_predict status");
    assert_float_array_close(predictions, expected, 3, 1e-6f, "fb_linear_regression_predict output");
}

static void test_fb_linear_regression_predict_invalid_args(void) {
    TEST_CASE("fb_linear_regression_predict rejects invalid arguments");

    const float X[3] = {0.0f, 1.0f, 2.0f};
    const float coef[1] = {2.0f};

    ASSERT_EQ_INT((int)fb_linear_regression_predict(X, coef, 1.0f, 3, 1, NULL), (int)FB_STATUS_INVALID_ARG, "fb_linear_regression_predict rejects null predictions");
}

int main(void) {
    TEST_SUITE("fb_linear_regression_predict basic");
    reset_test_stats();

    test_fb_linear_regression_predict_evaluates_affine_line();
    test_fb_linear_regression_predict_invalid_args();

    print_test_summary("fb_linear_regression_predict basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}