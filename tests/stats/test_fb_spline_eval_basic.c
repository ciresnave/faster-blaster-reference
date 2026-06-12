#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_eval_matches_affine_interpolation(void) {
    TEST_CASE("fb_spline_eval matches affine interpolation on a linear spline");

    const float query[2] = {0.25f, 1.75f};
    const float expected[2] = {0.5f, 3.5f};
    float output[2] = {0.0f, 0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_slope_two_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create slope-two linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval(handle, query, output, 2), (int)FB_STATUS_SUCCESS, "fb_spline_eval status");
    assert_float_array_close(output, expected, 2, 1e-6f, "fb_spline_eval output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy evaluated spline");
}

static void test_fb_spline_eval_invalid_args(void) {
    TEST_CASE("fb_spline_eval rejects invalid arguments");

    const float query[1] = {0.5f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval(handle, query, NULL, 1), (int)FB_STATUS_INVALID_ARG, "fb_spline_eval rejects null output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy spline after invalid eval");
}

int main(void) {
    TEST_SUITE("fb_spline_eval basic");
    reset_test_stats();

    test_fb_spline_eval_matches_affine_interpolation();
    test_fb_spline_eval_invalid_args();

    print_test_summary("fb_spline_eval basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}