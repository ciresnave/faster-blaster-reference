#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_polynomial_spline_fit_recovers_quadratic_coefficients(void) {
    TEST_CASE("fb_polynomial_spline_fit recovers an exact quadratic fit");

    const float x[4] = {-1.0f, 0.0f, 1.0f, 2.0f};
    const float y[4] = {2.0f, 1.0f, 6.0f, 17.0f};
    const float expected[3] = {1.0f, 2.0f, 3.0f};
    float coef[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_polynomial_spline_fit(x, y, 4, 2, coef),
                  (int)FB_STATUS_SUCCESS,
                  "fb_polynomial_spline_fit status");
    assert_float_array_close(coef, expected, 3, 1e-4f, "fb_polynomial_spline_fit coefficients");
}

static void test_fb_polynomial_spline_fit_invalid_args(void) {
    TEST_CASE("fb_polynomial_spline_fit rejects underdetermined systems");

    const float x[2] = {0.0f, 1.0f};
    const float y[2] = {1.0f, 3.0f};
    float coef[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_polynomial_spline_fit(x, y, 2, 2, coef),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_polynomial_spline_fit rejects too few samples");
}

int main(void) {
    TEST_SUITE("fb_polynomial_spline_fit basic");
    reset_test_stats();

    test_fb_polynomial_spline_fit_recovers_quadratic_coefficients();
    test_fb_polynomial_spline_fit_invalid_args();

    print_test_summary("fb_polynomial_spline_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}