#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_set_placement_success(void) {
    TEST_CASE("fb_fft_set_placement accepts placement modes on a valid plan");

    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_placement(plan, 0), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_placement mode 0");
    ASSERT_EQ_INT((int)fb_fft_set_placement(plan, 1), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_placement mode 1");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_placement_invalid_args(void) {
    TEST_CASE("fb_fft_set_placement rejects NULL plan");

    ASSERT_EQ_INT((int)fb_fft_set_placement(NULL, 0), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_placement NULL plan");
}

int main(void) {
    TEST_SUITE("fb_fft_set_placement_basic");
    test_fb_fft_set_placement_success();
    test_fb_fft_set_placement_invalid_args();
    print_test_summary("fb_fft_set_placement_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}