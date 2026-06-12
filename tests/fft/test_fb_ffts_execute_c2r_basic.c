#include "fb_fft.h"
#include "test_common.h"

static void test_fb_ffts_execute_c2r_executes_unbound_plan(void) {
    TEST_CASE("fb_ffts_execute_c2r executes an unbound plan with override arrays");

    float _Complex in[5] = {8.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float out[8] = {0.0F};
    float max_error = 0.0F;

    fb_fft_plan_t *plan = fb_ffts_plan_c2r_1d(8, NULL, NULL, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_execute_c2r plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_ffts_execute_c2r(plan, in, out), (int)FB_STATUS_SUCCESS,
                  "fb_ffts_execute_c2r status");
    for (int index = 0; index < 8; ++index) {
        float error = fabsf(out[index] - 1.0F);
        if (error > max_error) {
            max_error = error;
        }
    }
    ASSERT_TRUE(max_error < 1e-5F, "fb_ffts_execute_c2r constant output");
    fb_fft_plan_destroy(plan);
}

static void test_fb_ffts_execute_c2r_rejects_invalid_args(void) {
    TEST_CASE("fb_ffts_execute_c2r rejects invalid arguments");

    float _Complex in[5] = {0.0F};
    float out[8] = {0.0F};
    fb_fft_plan_t *plan = fb_ffts_plan_c2r_1d(8, NULL, NULL, FB_FFT_ESTIMATE);

    ASSERT_EQ_INT((int)fb_ffts_execute_c2r(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_ffts_execute_c2r rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_ffts_execute_c2r invalid-arg plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_ffts_execute_c2r(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_ffts_execute_c2r rejects NULL input");
    ASSERT_EQ_INT((int)fb_ffts_execute_c2r(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_ffts_execute_c2r rejects NULL output");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_ffts_execute_c2r_basic");
    test_fb_ffts_execute_c2r_executes_unbound_plan();
    test_fb_ffts_execute_c2r_rejects_invalid_args();
    print_test_summary("fb_ffts_execute_c2r_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
