#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_set_parameter_success(void) {
    TEST_CASE("fb_fft_set_parameter accepts a valid plan and key/value pair");

    int value = 42;
    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_set_parameter(plan, "dummy", &value), (int)FB_STATUS_SUCCESS,
                  "fb_fft_set_parameter valid plan");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_parameter_invalid_args(void) {
    TEST_CASE("fb_fft_set_parameter rejects NULL plan");

    int value = 7;
    ASSERT_EQ_INT((int)fb_fft_set_parameter(NULL, "dummy", &value), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_set_parameter NULL plan");
}

int main(void) {
    TEST_SUITE("fb_fft_set_parameter_basic");
    test_fb_fft_set_parameter_success();
    test_fb_fft_set_parameter_invalid_args();
    print_test_summary("fb_fft_set_parameter_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}