#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_min_max_reports_knot_extrema(void) {
    TEST_CASE("fb_spline_min_max reports the minimum and maximum knot values");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {3.0f, -2.0f, 4.0f};
    float min_v = 0.0f;
    float max_v = 0.0f;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 3, &handle),
                  (int)FB_STATUS_SUCCESS,
                  "create spline for min/max");
    ASSERT_EQ_INT((int)fb_spline_min_max(handle, &min_v, &max_v),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spline_min_max status");
    ASSERT_EQ_FLT(min_v, -2.0f, 1e-6f, "fb_spline_min_max minimum");
    ASSERT_EQ_FLT(max_v, 4.0f, 1e-6f, "fb_spline_min_max maximum");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy min/max spline");
}

static void test_fb_spline_min_max_invalid_args(void) {
    TEST_CASE("fb_spline_min_max rejects invalid arguments");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {0.0f, 1.0f, 2.0f};
    float min_v = 0.0f;
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 3, &handle),
                  (int)FB_STATUS_SUCCESS,
                  "create invalid-arg min/max spline");
    ASSERT_EQ_INT((int)fb_spline_min_max(handle, &min_v, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spline_min_max rejects null maximum output");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "destroy invalid-arg min/max spline");
}

int main(void) {
    TEST_SUITE("fb_spline_min_max basic");
    reset_test_stats();

    test_fb_spline_min_max_reports_knot_extrema();
    test_fb_spline_min_max_invalid_args();

    print_test_summary("fb_spline_min_max basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}