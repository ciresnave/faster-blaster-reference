#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_find_roots_locates_linear_zero_crossing(void) {
    TEST_CASE("fb_spline_find_roots locates a zero crossing on a linear spline segment");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {-1.0f, 1.0f, 3.0f};
    float roots[2] = {0.0f, 0.0f};
    int n_roots = 0;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 3, &handle),
                  (int)FB_STATUS_SUCCESS,
                  "create spline for root finding");
    ASSERT_EQ_INT((int)fb_spline_find_roots(handle, roots, &n_roots),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spline_find_roots status");
    ASSERT_EQ_INT(n_roots, 1, "fb_spline_find_roots root count");
    ASSERT_EQ_FLT(roots[0], 0.5f, 1e-4f, "fb_spline_find_roots root location");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy root-finding spline");
}

static void test_fb_spline_find_roots_invalid_args(void) {
    TEST_CASE("fb_spline_find_roots rejects invalid arguments");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {-1.0f, 1.0f, 3.0f};
    float roots[2] = {0.0f, 0.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 3, &handle),
                  (int)FB_STATUS_SUCCESS,
                  "create invalid-arg root spline");
    ASSERT_EQ_INT((int)fb_spline_find_roots(handle, roots, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spline_find_roots rejects null count");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy invalid-arg root spline");
}

int main(void) {
    TEST_SUITE("fb_spline_find_roots basic");
    reset_test_stats();

    test_fb_spline_find_roots_locates_linear_zero_crossing();
    test_fb_spline_find_roots_invalid_args();

    print_test_summary("fb_spline_find_roots basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}