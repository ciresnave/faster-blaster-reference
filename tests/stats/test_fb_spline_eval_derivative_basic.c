#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_eval_derivative_matches_affine_slope(void) {
    TEST_CASE("fb_spline_eval_derivative returns the affine slope and zero curvature");

    const float query[2] = {0.5f, 1.5f};
    const float expected_first[2] = {2.0f, 2.0f};
    const float query_second[1] = {1.0f};
    float first_order[2] = {0.0f, 0.0f};
    float second_order[1] = {1.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_slope_two_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create slope-two linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_derivative(handle, query, first_order, 1, 2), (int)FB_STATUS_SUCCESS, "fb_spline_eval_derivative first-order status");
    assert_float_array_close(first_order, expected_first, 2, 5e-3f, "fb_spline_eval_derivative first-order output");
    ASSERT_EQ_INT((int)fb_spline_eval_derivative(handle, query_second, second_order, 2, 1), (int)FB_STATUS_SUCCESS, "fb_spline_eval_derivative second-order status");
    ASSERT_EQ_FLT(second_order[0], 0.0f, 5e-2f, "fb_spline_eval_derivative second-order output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy derivative spline");
}

static void test_fb_spline_eval_derivative_invalid_args(void) {
    TEST_CASE("fb_spline_eval_derivative rejects invalid arguments");

    const float query[1] = {0.5f};
    float output[1] = {0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_derivative(handle, query, output, 0, 1), (int)FB_STATUS_INVALID_ARG, "fb_spline_eval_derivative rejects zero order");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy derivative invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_eval_derivative basic");
    reset_test_stats();

    test_fb_spline_eval_derivative_matches_affine_slope();
    test_fb_spline_eval_derivative_invalid_args();

    print_test_summary("fb_spline_eval_derivative basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}