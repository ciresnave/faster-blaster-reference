#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_create_plan_many_supported_variants(void) {
    TEST_CASE("fb_fft_create_plan_many creates supported batched and multidimensional plans");

    int dims_1d[1] = {8};
    int dims_2d[2] = {4, 4};

    fb_fft_plan_t *batched_plan =
        fb_fft_create_plan_many(1, dims_1d, 2, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *single_precision_plan =
        fb_fft_create_plan_many(1, dims_1d, 3, FB_FFT_TRANSFORM_R2C, FB_FFT_PRECISION_SINGLE);
    fb_fft_plan_t *plan_2d =
        fb_fft_create_plan_many(2, dims_2d, 1, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);

    ASSERT_TRUE(batched_plan != NULL, "fb_fft_create_plan_many batched 1D plan");
    ASSERT_TRUE(single_precision_plan != NULL, "fb_fft_create_plan_many single-precision plan");
    ASSERT_TRUE(plan_2d != NULL, "fb_fft_create_plan_many 2D plan");

    fb_fft_destroy(batched_plan);
    fb_fft_destroy(single_precision_plan);
    fb_fft_destroy(plan_2d);
}

static void test_fb_fft_create_plan_many_invalid_args(void) {
    TEST_CASE("fb_fft_create_plan_many rejects invalid arguments");

    int dims[1] = {8};

    ASSERT_TRUE(fb_fft_create_plan_many(0, dims, 1, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_many rejects zero rank");
    ASSERT_TRUE(fb_fft_create_plan_many(1, NULL, 1, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_many rejects NULL dims");
    ASSERT_TRUE(fb_fft_create_plan_many(1, dims, 0, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_create_plan_many rejects zero batch count");
}

int main(void) {
    TEST_SUITE("fb_fft_create_plan_many_basic");
    test_fb_fft_create_plan_many_supported_variants();
    test_fb_fft_create_plan_many_invalid_args();
    print_test_summary("fb_fft_create_plan_many_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}