#include "fb_fft.h"
#include "test_common.h"

static fb_fft_plan_t *make_plan(void) {
    return fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
}

static void test_fb_fft_get_workspace_size_success(void) {
    TEST_CASE("fb_fft_get_workspace_size returns a positive workspace size");

    size_t bytes = 0;
    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_get_workspace_size(plan, &bytes), (int)FB_STATUS_SUCCESS,
                  "fb_fft_get_workspace_size valid plan");
    ASSERT_TRUE(bytes > 0, "workspace size positive");
    fb_fft_destroy(plan);
}

static void test_fb_fft_get_workspace_size_invalid_args(void) {
    TEST_CASE("fb_fft_get_workspace_size rejects invalid arguments");

    size_t bytes = 0;
    fb_fft_plan_t *plan = make_plan();
    ASSERT_TRUE(plan != NULL, "plan created for invalid-arg test");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_get_workspace_size(NULL, &bytes), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_get_workspace_size NULL plan");
    ASSERT_EQ_INT((int)fb_fft_get_workspace_size(plan, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_get_workspace_size NULL output");
    fb_fft_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_get_workspace_size_basic");
    test_fb_fft_get_workspace_size_success();
    test_fb_fft_get_workspace_size_invalid_args();
    print_test_summary("fb_fft_get_workspace_size_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}