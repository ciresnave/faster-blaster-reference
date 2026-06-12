#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_create_plan_3d_supported_variants(void) {
    TEST_CASE("fb_fft_create_plan_3d creates supported 3D plan variants");

    fb_fft_plan_t *double_plan = fb_fft_create_plan_3d(2, 2, 2, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *single_plan = fb_fft_create_plan_3d(2, 2, 2, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_SINGLE);

    ASSERT_TRUE(double_plan != NULL, "fb_fft_create_plan_3d double plan");
    ASSERT_TRUE(single_plan != NULL, "fb_fft_create_plan_3d single plan");

    fb_fft_destroy(double_plan);
    fb_fft_destroy(single_plan);
}

static void test_fb_fft_create_plan_3d_invalid_args(void) {
    TEST_CASE("fb_fft_create_plan_3d rejects invalid arguments");

    ASSERT_TRUE(fb_fft_create_plan_3d(0, 2, 2, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_3d rejects zero depth");
    ASSERT_TRUE(fb_fft_create_plan_3d(2, 2, 2, FB_FFT_TRANSFORM_R2C, FB_FFT_PRECISION_SINGLE) == NULL,
                "fb_fft_create_plan_3d rejects unsupported single transform");
    ASSERT_TRUE(fb_fft_create_plan_3d(2, 2, 2, 999, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_3d rejects unknown transform");
}

int main(void) {
    TEST_SUITE("fb_fft_create_plan_3d_basic");
    test_fb_fft_create_plan_3d_supported_variants();
    test_fb_fft_create_plan_3d_invalid_args();
    print_test_summary("fb_fft_create_plan_3d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}