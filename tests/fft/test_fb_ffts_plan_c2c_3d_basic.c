/*
 * test_fb_ffts_plan_c2c_3d_basic.c - Tests fb_ffts_plan_c2c_3d
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_fb_ffts_plan_c2c_3d_executes_bound_transform(void) {
    TEST_CASE("fb_ffts_plan_c2c_3d executes a bound forward transform");

    float _Complex in[8];
    float _Complex out[8] = {0};
    float max_other = 0.0F;

    for (int index = 0; index < 8; ++index) {
        in[index] = csetf(1.0F, 0.0F);
    }

    fb_fft_plan_t *plan = fb_ffts_plan_c2c_3d(2, 2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_c2c_3d plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_ffts_plan_c2c_3d execute status");
    ASSERT_TRUE(fabsf(crealf(out[0]) - 8.0F) < 1e-5F, "fb_ffts_plan_c2c_3d DC real");
    ASSERT_TRUE(fabsf(cimagf(out[0])) < 1e-5F, "fb_ffts_plan_c2c_3d DC imag");

    for (int index = 1; index < 8; ++index) {
        float magnitude = cabsf(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-5F, "fb_ffts_plan_c2c_3d non-DC bins");
    fb_fft_plan_destroy(plan);
}

static void test_fb_ffts_plan_c2c_3d_rejects_invalid_sizes(void) {
    TEST_CASE("fb_ffts_plan_c2c_3d rejects invalid sizes");

    ASSERT_TRUE(fb_ffts_plan_c2c_3d(0, 2, 2, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_3d rejects zero depth");
    ASSERT_TRUE(fb_ffts_plan_c2c_3d(2, -1, 2, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_3d rejects negative rows");
    ASSERT_TRUE(fb_ffts_plan_c2c_3d(2, 2, 0, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_c2c_3d rejects zero columns");
}

int main(void) {
    TEST_SUITE("fb_ffts_plan_c2c_3d_basic");
    test_fb_ffts_plan_c2c_3d_executes_bound_transform();
    test_fb_ffts_plan_c2c_3d_rejects_invalid_sizes();
    print_test_summary("fb_ffts_plan_c2c_3d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
