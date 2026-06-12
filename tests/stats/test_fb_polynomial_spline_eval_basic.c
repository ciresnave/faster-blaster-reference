#include "fb_stats.h"
#include "test_common.h"

static void test_fb_polynomial_spline_eval_uses_horner_scheme(void) {
    TEST_CASE("fb_polynomial_spline_eval evaluates a polynomial via Horner's method");

    const float coef[3] = {1.0f, 2.0f, 3.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_polynomial_spline_eval(coef, 2, 2.0f, &result),
                  (int)FB_STATUS_SUCCESS,
                  "fb_polynomial_spline_eval status");
    ASSERT_EQ_FLT(result, 17.0f, 1e-6f, "fb_polynomial_spline_eval result");
}

static void test_fb_polynomial_spline_eval_invalid_args(void) {
    TEST_CASE("fb_polynomial_spline_eval rejects invalid arguments");

    const float coef[1] = {1.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_polynomial_spline_eval(coef, -1, 0.0f, &result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_polynomial_spline_eval rejects negative degree");
}

int main(void) {
    TEST_SUITE("fb_polynomial_spline_eval basic");
    reset_test_stats();

    test_fb_polynomial_spline_eval_uses_horner_scheme();
    test_fb_polynomial_spline_eval_invalid_args();

    print_test_summary("fb_polynomial_spline_eval basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}