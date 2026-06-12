#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_plan_creates_alias_plan(void) {
    TEST_CASE("fb_fft_plan creates a valid alias plan");

    fb_fft_plan_t *plan = fb_fft_plan(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan valid alias plan");
    fb_fft_destroy(plan);
}

static void test_fb_fft_plan_invalid_args(void) {
    TEST_CASE("fb_fft_plan rejects invalid arguments");

    ASSERT_TRUE(fb_fft_plan(0, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_plan rejects zero length");
    ASSERT_TRUE(fb_fft_plan(8, 999, FB_FFT_PRECISION_DOUBLE) == NULL,
                "fb_fft_plan rejects unknown transform");
}

int main(void) {
    TEST_SUITE("fb_fft_plan_basic");
    test_fb_fft_plan_creates_alias_plan();
    test_fb_fft_plan_invalid_args();
    print_test_summary("fb_fft_plan_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}