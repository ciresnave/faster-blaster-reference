#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_get_coefficients_returns_linear_zero_curvature(void) {
    TEST_CASE("fb_spline_get_coefficients returns zero curvature for a linear spline");

    const float expected[3] = {0.0f, 0.0f, 0.0f};
    float coefficients[3] = {1.0f, 1.0f, 1.0f};
    int n = 0;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_get_coefficients(handle, coefficients, &n), (int)FB_STATUS_SUCCESS, "fb_spline_get_coefficients status");
    ASSERT_EQ_INT(n, 3, "fb_spline_get_coefficients count");
    assert_float_array_close(coefficients, expected, 3, 1e-6f, "fb_spline_get_coefficients output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy coefficients spline");
}

static void test_fb_spline_get_coefficients_invalid_args(void) {
    TEST_CASE("fb_spline_get_coefficients rejects invalid arguments");

    float coefficients[3] = {0.0f, 0.0f, 0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_get_coefficients(handle, coefficients, NULL), (int)FB_STATUS_INVALID_ARG, "fb_spline_get_coefficients rejects null count");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy coefficients invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_get_coefficients basic");
    reset_test_stats();

    test_fb_spline_get_coefficients_returns_linear_zero_curvature();
    test_fb_spline_get_coefficients_invalid_args();

    print_test_summary("fb_spline_get_coefficients basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}