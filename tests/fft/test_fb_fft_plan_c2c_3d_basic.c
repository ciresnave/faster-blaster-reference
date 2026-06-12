/*
 * test_fb_fft_plan_c2c_3d_basic.c - Tests fb_fft_plan_c2c_3d
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_c2c_3d_executes_bound_transform(void) {
    TEST_CASE("fb_fft_plan_c2c_3d executes a bound forward transform");

    double _Complex in[8];
    double _Complex out[8] = {0};
    double max_other = 0.0;

    for (int index = 0; index < 8; ++index) {
        in[index] = cset(1.0, 0.0);
    }

    fb_fft_plan_t *plan = fb_fft_plan_c2c_3d(2, 2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan_c2c_3d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_fft_plan_c2c_3d execute status");
    ASSERT_EQ_DBL(creal(out[0]), 8.0, 1e-9, "fb_fft_plan_c2c_3d DC real");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "fb_fft_plan_c2c_3d DC imag");

    for (int index = 1; index < 8; ++index) {
        double magnitude = cabs(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "fb_fft_plan_c2c_3d non-DC bins");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_plan_c2c_3d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_fft_plan_c2c_3d rejects invalid sizes");

    ASSERT_TRUE(fb_fft_plan_c2c_3d(0, 2, 2, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_c2c_3d rejects zero depth");
    ASSERT_TRUE(fb_fft_plan_c2c_3d(2, -1, 2, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_c2c_3d rejects negative rows");
    ASSERT_TRUE(fb_fft_plan_c2c_3d(2, 2, 0, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_c2c_3d rejects zero columns");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_c2c_3d_basic");
    test_fb_fft_plan_c2c_3d_executes_bound_transform();
    test_fb_fft_plan_c2c_3d_rejects_invalid_sizes();
    print_test_summary("fb_fft_plan_c2c_3d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
