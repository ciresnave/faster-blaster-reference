#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_set_scale_success(void) {
    TEST_CASE("fb_fft_set_scale accepts representative scale factors");

    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_scale(plan, 0.5), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_scale fractional");
    ASSERT_EQ_INT((int)fb_fft_set_scale(plan, 0.0), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_scale zero");
    ASSERT_EQ_INT((int)fb_fft_set_scale(plan, -2.0), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_scale negative");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_scale_invalid_args(void) {
    TEST_CASE("fb_fft_set_scale rejects NULL plan");

    ASSERT_EQ_INT((int)fb_fft_set_scale(NULL, 1.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_scale NULL plan");
}

int main(void) {
    TEST_SUITE("fb_fft_set_scale_basic");
    test_fb_fft_set_scale_success();
    test_fb_fft_set_scale_invalid_args();
    print_test_summary("fb_fft_set_scale_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}