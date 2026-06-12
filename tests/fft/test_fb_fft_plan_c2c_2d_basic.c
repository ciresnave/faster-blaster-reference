#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_c2c_2d_executes_bound_transform(void) {
    TEST_CASE("fb_fft_plan_c2c_2d executes a bound forward transform");

    double _Complex in[4];
    double _Complex out[4] = {0};
    double max_other = 0.0;

    for (int index = 0; index < 4; ++index) {
        in[index] = 1.0;
    }

    fb_fft_plan_t *plan = fb_fft_plan_c2c_2d(2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan_c2c_2d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS,
                  "fb_fft_plan_c2c_2d execute status");
    ASSERT_EQ_DBL(creal(out[0]), 4.0, 1e-9, "fb_fft_plan_c2c_2d DC real");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "fb_fft_plan_c2c_2d DC imag");

    for (int index = 1; index < 4; ++index) {
        double magnitude = cabs(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "fb_fft_plan_c2c_2d non-DC bins");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_plan_c2c_2d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_fft_plan_c2c_2d rejects invalid sizes");

    ASSERT_TRUE(fb_fft_plan_c2c_2d(0, 2, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_c2c_2d rejects zero rows");
    ASSERT_TRUE(fb_fft_plan_c2c_2d(2, -2, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_fft_plan_c2c_2d rejects negative columns");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_c2c_2d_basic");
    test_fb_fft_plan_c2c_2d_executes_bound_transform();
    test_fb_fft_plan_c2c_2d_rejects_invalid_sizes();
    print_test_summary("fb_fft_plan_c2c_2d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}