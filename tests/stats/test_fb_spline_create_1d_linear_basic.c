#include "fb_stats.h"
#include "test_common.h"

static void test_fb_spline_create_1d_linear_creates_evaluable_handle(void) {
    TEST_CASE("fb_spline_create_1d_linear creates an evaluable linear spline");

    const float x[3] = {0.0f, 1.0f, 2.0f};
    const float y[3] = {0.0f, 2.0f, 4.0f};
    float query = 1.25f;
    float value = 0.0f;
    fb_spline_t *handle = NULL;

    fb_status_t status = fb_spline_create_1d_linear(x, y, 3, &handle);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_spline_create_1d_linear status");
    ASSERT_TRUE(handle != NULL, "fb_spline_create_1d_linear returned handle");
    ASSERT_EQ_INT((int)fb_spline_eval(handle, &query, &value, 1), (int)FB_STATUS_SUCCESS, "fb_spline_eval on linear handle");
    ASSERT_EQ_FLT(value, 2.5f, 1e-6f, "fb_spline_create_1d_linear preserves affine interpolation");
    ASSERT_EQ_INT((int)fb_spline_destroy(handle), (int)FB_STATUS_SUCCESS, "fb_spline_destroy linear handle");
}

static void test_fb_spline_create_1d_linear_invalid_args(void) {
    TEST_CASE("fb_spline_create_1d_linear rejects invalid arguments");

    const float x[2] = {0.0f, 1.0f};
    const float y[2] = {0.0f, 1.0f};
    fb_spline_t *handle = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(NULL, y, 2, &handle), (int)FB_STATUS_INVALID_ARG, "fb_spline_create_1d_linear rejects null x");
    ASSERT_EQ_INT((int)fb_spline_create_1d_linear(x, y, 1, &handle), (int)FB_STATUS_INVALID_ARG, "fb_spline_create_1d_linear rejects too few points");
}

int main(void) {
    TEST_SUITE("fb_spline_create_1d_linear basic");
    reset_test_stats();

    test_fb_spline_create_1d_linear_creates_evaluable_handle();
    test_fb_spline_create_1d_linear_invalid_args();

    print_test_summary("fb_spline_create_1d_linear basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}