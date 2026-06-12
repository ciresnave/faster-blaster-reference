#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_create_2d_cubic_interpolates_plane(void) {
    TEST_CASE("fb_spline_create_2d_cubic reproduces a planar surface on a 2x2 grid");

    const float x[2] = {0.0f, 1.0f};
    const float y[2] = {0.0f, 1.0f};
    const float z[4] = {
        0.0f, 1.0f,
        1.0f, 2.0f
    };
    const float query[2] = {0.25f, 0.50f};
    float value = 0.0f;
    fb_spline_t *handle = NULL;

    fb_status_t status = fb_spline_create_2d_cubic(x, y, z, 2, 2, 0, &handle);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_spline_create_2d_cubic status");
    ASSERT_EQ_INT((int)fb_spline_eval(handle, query, &value, 1), (int)FB_STATUS_SUCCESS, "fb_spline_eval 2d cubic handle");
    ASSERT_EQ_FLT(value, 0.75f, 1e-6f, "fb_spline_create_2d_cubic plane evaluation");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "fb_spline_destroy 2d cubic handle");
}

static void test_fb_spline_create_2d_cubic_invalid_args(void) {
    TEST_CASE("fb_spline_create_2d_cubic rejects invalid arguments");

    const float x[2] = {0.0f, 1.0f};
    const float y[2] = {0.0f, 1.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_2d_cubic(x, y, NULL, 2, 2, 0, &handle), (int)FB_STATUS_INVALID_ARG, "fb_spline_create_2d_cubic rejects null z");
}

int main(void) {
    TEST_SUITE("fb_spline_create_2d_cubic basic");
    reset_test_stats();

    test_fb_spline_create_2d_cubic_interpolates_plane();
    test_fb_spline_create_2d_cubic_invalid_args();

    print_test_summary("fb_spline_create_2d_cubic basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}