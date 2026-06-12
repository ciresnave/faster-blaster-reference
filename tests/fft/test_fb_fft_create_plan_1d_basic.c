#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_create_plan_1d_supported_variants(void) {
    TEST_CASE("fb_fft_create_plan_1d creates supported 1D plan variants");

    fb_fft_plan_t *c2c_plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *d2z_plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_D2Z, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *single_plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_R2C, FB_FFT_PRECISION_SINGLE);

    ASSERT_TRUE(c2c_plan != NULL, "fb_fft_create_plan_1d double C2C plan");
    ASSERT_TRUE(d2z_plan != NULL, "fb_fft_create_plan_1d double D2Z plan");
    ASSERT_TRUE(single_plan != NULL, "fb_fft_create_plan_1d single R2C plan");

    fb_fft_destroy(c2c_plan);
    fb_fft_destroy(d2z_plan);
    fb_fft_destroy(single_plan);
}

static void test_fb_fft_create_plan_1d_invalid_args(void) {
    TEST_CASE("fb_fft_create_plan_1d rejects invalid arguments");

    ASSERT_TRUE(fb_fft_create_plan_1d(0, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_1d rejects zero length");
    ASSERT_TRUE(fb_fft_create_plan_1d(-4, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_1d rejects negative length");
    ASSERT_TRUE(fb_fft_create_plan_1d(8, 999, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_1d rejects unknown transform");
}

int main(void) {
    TEST_SUITE("fb_fft_create_plan_1d_basic");
    test_fb_fft_create_plan_1d_supported_variants();
    test_fb_fft_create_plan_1d_invalid_args();
    print_test_summary("fb_fft_create_plan_1d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}