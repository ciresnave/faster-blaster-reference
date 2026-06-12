#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_eval_integral_matches_affine_area(void) {
    TEST_CASE("fb_spline_eval_integral matches the exact area under an affine spline");

    float integral = 0.0f;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_integral(handle, 0.0f, 2.0f, &integral), (int)FB_STATUS_SUCCESS, "fb_spline_eval_integral status");
    ASSERT_EQ_FLT(integral, 2.0f, 1e-3f, "fb_spline_eval_integral output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy integral spline");
}

static void test_fb_spline_eval_integral_invalid_args(void) {
    TEST_CASE("fb_spline_eval_integral rejects invalid arguments");

    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_eval_integral(handle, 0.0f, 1.0f, NULL), (int)FB_STATUS_INVALID_ARG, "fb_spline_eval_integral rejects null result");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy integral invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_eval_integral basic");
    reset_test_stats();

    test_fb_spline_eval_integral_matches_affine_area();
    test_fb_spline_eval_integral_invalid_args();

    print_test_summary("fb_spline_eval_integral basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}