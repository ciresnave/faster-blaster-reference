#include "fb_stats.h"
#include "test_common.h"

static void test_fb_bspline_eval_rejects_invalid_args(void) {
    TEST_SUITE("fb_bspline_eval basic");
    TEST_CASE("fb_bspline_eval rejects invalid arguments");

    const float knots[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float ctrl[3] = {0.0f, 1.0f, 0.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_bspline_eval(1, NULL, ctrl, 3, 1.5f, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_bspline_eval rejects null knots");
    ASSERT_EQ_INT((int)fb_bspline_eval(1, knots, NULL, 3, 1.5f, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_bspline_eval rejects null ctrl");
    ASSERT_EQ_INT((int)fb_bspline_eval(1, knots, ctrl, 3, 1.5f, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_bspline_eval rejects null result");
    ASSERT_EQ_INT((int)fb_bspline_eval(-1, knots, ctrl, 3, 1.5f, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_bspline_eval rejects negative degree");
}

static void test_fb_bspline_eval_linear_case_returns_midpoint_value(void) {
    TEST_CASE("fb_bspline_eval returns the expected linear midpoint");

    const float knots[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float ctrl[3] = {0.0f, 1.0f, 0.0f};
    float result = -1.0f;

    ASSERT_EQ_INT((int)fb_bspline_eval(1, knots, ctrl, 3, 1.5f, &result), (int)FB_STATUS_SUCCESS,
                  "fb_bspline_eval status");
    ASSERT_EQ_FLT(result, 0.5f, 1e-6f, "fb_bspline_eval midpoint value");
}

int main(void) {
    reset_test_stats();
    test_fb_bspline_eval_rejects_invalid_args();
    test_fb_bspline_eval_linear_case_returns_midpoint_value();
    print_test_summary("fb_bspline_eval basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}