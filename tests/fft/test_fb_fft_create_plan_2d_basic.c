#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_create_plan_2d_supported_variants(void) {
    TEST_CASE("fb_fft_create_plan_2d creates supported 2D plan variants");

    fb_fft_plan_t *c2c_plan = fb_fft_create_plan_2d(4, 4, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *r2c_plan = fb_fft_create_plan_2d(4, 4, FB_FFT_TRANSFORM_R2C, FB_FFT_PRECISION_DOUBLE);

    ASSERT_TRUE(c2c_plan != NULL, "fb_fft_create_plan_2d double C2C plan");
    ASSERT_TRUE(r2c_plan != NULL, "fb_fft_create_plan_2d double R2C plan");

    fb_fft_destroy(c2c_plan);
    fb_fft_destroy(r2c_plan);
}

static void test_fb_fft_create_plan_2d_invalid_args(void) {
    TEST_CASE("fb_fft_create_plan_2d rejects invalid arguments");

    ASSERT_TRUE(fb_fft_create_plan_2d(0, 4, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_2d rejects zero rows");
    ASSERT_TRUE(fb_fft_create_plan_2d(4, -1, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_2d rejects negative columns");
    ASSERT_TRUE(fb_fft_create_plan_2d(4, 4, 999, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_2d rejects unknown transform");
}

int main(void) {
    TEST_SUITE("fb_fft_create_plan_2d_basic");
    test_fb_fft_create_plan_2d_supported_variants();
    test_fb_fft_create_plan_2d_invalid_args();
    print_test_summary("fb_fft_create_plan_2d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}