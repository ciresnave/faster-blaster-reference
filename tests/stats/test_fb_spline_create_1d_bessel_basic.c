#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_create_1d_bessel_reproduces_affine_data(void) {
    TEST_CASE("fb_spline_create_1d_bessel reproduces affine data exactly");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {0.0f, 2.0f, 4.0f};
    float query = 1.5f;
    float value = 0.0f;
    fb_spline_t *handle = NULL;

    fb_status_t status = fb_spline_create_1d_bessel(x, y, 3, &handle);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_spline_create_1d_bessel status");
    ASSERT_EQ_INT((int)fb_spline_eval(handle, &query, &value, 1), (int)FB_STATUS_SUCCESS, "fb_spline_eval bessel handle");
    ASSERT_EQ_FLT(value, 3.0f, 1e-5f, "fb_spline_create_1d_bessel affine evaluation");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "fb_spline_destroy bessel handle");
}

static void test_fb_spline_create_1d_bessel_invalid_args(void) {
    TEST_CASE("fb_spline_create_1d_bessel rejects invalid arguments");

    const float y[3] = {0.0f, 2.0f, 4.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_bessel(NULL, y, 3, &handle), (int)FB_STATUS_INVALID_ARG, "fb_spline_create_1d_bessel rejects null x");
}

int main(void) {
    TEST_SUITE("fb_spline_create_1d_bessel basic");
    reset_test_stats();

    test_fb_spline_create_1d_bessel_reproduces_affine_data();
    test_fb_spline_create_1d_bessel_invalid_args();

    print_test_summary("fb_spline_create_1d_bessel basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}