#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_create_1d_akima_reproduces_affine_data(void) {
    TEST_CASE("fb_spline_create_1d_akima reproduces affine data exactly");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {0.0f, 2.0f, 4.0f};
    float query = 0.5f;
    float value = 0.0f;
    fb_spline_t *handle = NULL;

    fb_status_t status = fb_spline_create_1d_akima(x, y, 3, &handle);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_spline_create_1d_akima status");
    ASSERT_EQ_INT((int)fb_spline_eval(handle, &query, &value, 1), (int)FB_STATUS_SUCCESS, "fb_spline_eval akima handle");
    ASSERT_EQ_FLT(value, 1.0f, 1e-5f, "fb_spline_create_1d_akima affine evaluation");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "fb_spline_destroy akima handle");
}

static void test_fb_spline_create_1d_akima_invalid_args(void) {
    TEST_CASE("fb_spline_create_1d_akima rejects invalid arguments");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_akima(x, NULL, 3, &handle), (int)FB_STATUS_INVALID_ARG, "fb_spline_create_1d_akima rejects null y");
}

int main(void) {
    TEST_SUITE("fb_spline_create_1d_akima basic");
    reset_test_stats();

    test_fb_spline_create_1d_akima_reproduces_affine_data();
    test_fb_spline_create_1d_akima_invalid_args();

    print_test_summary("fb_spline_create_1d_akima basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}