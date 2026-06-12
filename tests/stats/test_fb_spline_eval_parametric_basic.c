#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_eval_parametric_evaluates_each_dimension(void) {
    TEST_CASE("fb_spline_eval_parametric evaluates each component spline at the same parameter");

    fb_spline_t *splines[2] = {NULL, NULL};
    const float expected[2] = {1.5f, 3.0f};
    float result[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)create_identity_linear_spline(&splines[0]),
                  (int)FB_STATUS_SUCCESS,
                  "create identity parametric spline");
    ASSERT_EQ_INT((int)create_slope_two_linear_spline(&splines[1]),
                  (int)FB_STATUS_SUCCESS,
                  "create slope-two parametric spline");
    ASSERT_EQ_INT((int)fb_spline_eval_parametric(splines, 2, 1.5f, result),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spline_eval_parametric status");
    assert_float_array_close(result, expected, 2, 1e-6f, "fb_spline_eval_parametric result");
    ASSERT_EQ_INT((int)fb_spline_destroy(splines[0]), (int)FB_STATUS_SUCCESS, "destroy first parametric spline");
    ASSERT_EQ_INT((int)fb_spline_destroy(splines[1]), (int)FB_STATUS_SUCCESS, "destroy second parametric spline");
}

static void test_fb_spline_eval_parametric_invalid_args(void) {
    TEST_CASE("fb_spline_eval_parametric rejects null component splines");

    fb_spline_t *splines[2] = {NULL, NULL};
    float result[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)create_identity_linear_spline(&splines[0]),
                  (int)FB_STATUS_SUCCESS,
                  "create first invalid-arg spline");
    ASSERT_EQ_INT((int)fb_spline_eval_parametric(splines, 2, 0.5f, result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spline_eval_parametric rejects null member spline");
    ASSERT_EQ_INT((int)fb_spline_destroy(splines[0]), (int)FB_STATUS_SUCCESS, "destroy invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_eval_parametric basic");
    reset_test_stats();

    test_fb_spline_eval_parametric_evaluates_each_dimension();
    test_fb_spline_eval_parametric_invalid_args();

    print_test_summary("fb_spline_eval_parametric basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}