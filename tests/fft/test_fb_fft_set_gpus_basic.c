#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_set_gpus_success(void) {
    TEST_CASE("fb_fft_set_gpus accepts a valid plan");

    int gpu_ids[2] = {0, 1};
    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_gpus(plan, gpu_ids, 2), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_gpus valid plan");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_gpus_invalid_args(void) {
    TEST_CASE("fb_fft_set_gpus rejects NULL plan");

    int gpu_ids[1] = {0};
    ASSERT_EQ_INT((int)fb_fft_set_gpus(NULL, gpu_ids, 1), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_gpus NULL plan");
}

int main(void) {
    TEST_SUITE("fb_fft_set_gpus_basic");
    test_fb_fft_set_gpus_success();
    test_fb_fft_set_gpus_invalid_args();
    print_test_summary("fb_fft_set_gpus_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}