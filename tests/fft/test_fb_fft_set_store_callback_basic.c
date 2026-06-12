#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_set_store_callback_success(void) {
    TEST_CASE("fb_fft_set_store_callback accepts a valid plan and callback payload");

    int user_data = 9;
    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_store_callback(plan, (void *)1, &user_data),
                  (int)FB_STATUS_SUCCESS, "fb_fft_set_store_callback valid plan");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_store_callback_invalid_args(void) {
    TEST_CASE("fb_fft_set_store_callback rejects NULL plan");

    ASSERT_EQ_INT((int)fb_fft_set_store_callback(NULL, NULL, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_store_callback NULL plan");
}

int main(void) {
    TEST_SUITE("fb_fft_set_store_callback_basic");
    test_fb_fft_set_store_callback_success();
    test_fb_fft_set_store_callback_invalid_args();
    print_test_summary("fb_fft_set_store_callback_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}