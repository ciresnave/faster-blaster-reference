#include "fb_stats.h"
#include "test_common.h"

#include "test_spline_helpers.h"

static void test_fb_spline_get_breakpoints_returns_knot_locations(void) {
    TEST_CASE("fb_spline_get_breakpoints returns the spline knot locations");

    const float expected[3] = {0.0f, 1.0f, 2.0f};
    float breakpoints[3] = {0.0f, 0.0f, 0.0f};
    int n = 0;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_get_breakpoints(handle, breakpoints, &n), (int)FB_STATUS_SUCCESS, "fb_spline_get_breakpoints status");
    ASSERT_EQ_INT(n, 3, "fb_spline_get_breakpoints count");
    assert_float_array_close(breakpoints, expected, 3, 1e-6f, "fb_spline_get_breakpoints output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy breakpoints spline");
}

static void test_fb_spline_get_breakpoints_invalid_args(void) {
    TEST_CASE("fb_spline_get_breakpoints rejects invalid arguments");

    float breakpoints[3] = {0.0f, 0.0f, 0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)create_identity_linear_spline(&handle), (int)FB_STATUS_SUCCESS, "create identity linear spline");
    ASSERT_EQ_INT((int)fb_spline_get_breakpoints(handle, breakpoints, NULL), (int)FB_STATUS_INVALID_ARG, "fb_spline_get_breakpoints rejects null count");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy breakpoints invalid-arg spline");
}

int main(void) {
    TEST_SUITE("fb_spline_get_breakpoints basic");
    reset_test_stats();

    test_fb_spline_get_breakpoints_returns_knot_locations();
    test_fb_spline_get_breakpoints_invalid_args();

    print_test_summary("fb_spline_get_breakpoints basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}