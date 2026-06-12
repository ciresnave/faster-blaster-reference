#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_eval_kth_derivative_matches_linear_spline_orders(void) {
    TEST_CASE("fb_spline_eval_kth_derivative matches value, slope, and zero curvature for a linear spline");

    float value = 0.0f;
    float first = 0.0f;
    float second = 1.0f;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_slope_two_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create slope-two linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(handle, 1.5f, 0, &value),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spline_eval_kth_derivative zero-order status");
    ASSERT_EQ_FLT(value, 3.0f, 5e-3f, "fb_spline_eval_kth_derivative zero-order output");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(handle, 1.5f, 1, &first),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spline_eval_kth_derivative first-order status");
    ASSERT_EQ_FLT(first, 2.0f, 5e-3f, "fb_spline_eval_kth_derivative first-order output");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(handle, 1.5f, 2, &second),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spline_eval_kth_derivative second-order status");
    ASSERT_EQ_FLT(second, 0.0f, 5e-2f, "fb_spline_eval_kth_derivative second-order output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy kth-derivative spline");
}

static void test_fb_spline_eval_kth_derivative_rejects_invalid_args(void) {
    TEST_CASE("fb_spline_eval_kth_derivative rejects invalid arguments");

    float result = 0.0f;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(NULL, 0.5f, 1, &result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spline_eval_kth_derivative rejects null handle");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(handle, 0.5f, -1, &result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spline_eval_kth_derivative rejects negative order");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(handle, 0.5f, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spline_eval_kth_derivative rejects null result");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy kth-derivative invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_eval_kth_derivative basic");
    reset_test_stats();

    test_fb_spline_eval_kth_derivative_matches_linear_spline_orders();
    test_fb_spline_eval_kth_derivative_rejects_invalid_args();

    print_test_summary("fb_spline_eval_kth_derivative basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}