#include "fb_fft.h"
#include "test_common.h"

static void test_fb_ffts_plan_r2c_nd_executes_bound_transform(void) {
    TEST_CASE("fb_ffts_plan_r2c_nd executes a bound forward transform");

    int sizes[2] = {4, 4};
    float in[16] = {
        1.0F, 0.0F, 0.0F, 0.0F,
        0.0F, 0.0F, 0.0F, 0.0F,
        0.0F, 0.0F, 0.0F, 0.0F,
        0.0F, 0.0F, 0.0F, 0.0F,
    };
    float _Complex out[12] = {0};
    int all_finite = 1;

    fb_fft_plan_t *plan = fb_ffts_plan_r2c_nd(2, sizes, in, out, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_r2c_nd plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS,
                  "fb_ffts_plan_r2c_nd execute status");
    for (int index = 0; index < 12; ++index) {
        if (!isfinite((double)crealf(out[index])) || !isfinite((double)cimagf(out[index]))) {
            all_finite = 0;
        }
    }
    ASSERT_TRUE(fabsf(crealf(out[0]) - 1.0F) < 1e-5F, "fb_ffts_plan_r2c_nd DC real coefficient");
    ASSERT_TRUE(fabsf(cimagf(out[0])) < 1e-5F, "fb_ffts_plan_r2c_nd DC imaginary coefficient");
    ASSERT_TRUE(all_finite, "fb_ffts_plan_r2c_nd output is finite");
    fb_fft_plan_destroy(plan);
}

static void test_fb_ffts_plan_r2c_nd_rejects_invalid_sizes(void) {
    TEST_CASE("fb_ffts_plan_r2c_nd rejects invalid sizes");

    int invalid_sizes[2] = {4, 0};

    ASSERT_TRUE(fb_ffts_plan_r2c_nd(0, invalid_sizes, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_r2c_nd rejects zero dimensions");
    ASSERT_TRUE(fb_ffts_plan_r2c_nd(2, NULL, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_r2c_nd rejects NULL sizes");
    ASSERT_TRUE(fb_ffts_plan_r2c_nd(2, invalid_sizes, NULL, NULL, FB_FFT_ESTIMATE) == NULL,
                "fb_ffts_plan_r2c_nd rejects zero axis length");
}

int main(void) {
    TEST_SUITE("fb_ffts_plan_r2c_nd_basic");
    test_fb_ffts_plan_r2c_nd_executes_bound_transform();
    test_fb_ffts_plan_r2c_nd_rejects_invalid_sizes();
    print_test_summary("fb_ffts_plan_r2c_nd_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
