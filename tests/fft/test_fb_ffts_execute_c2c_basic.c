/*
 * test_fb_ffts_execute_c2c_basic.c - Tests fb_ffts_execute_c2c
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_executes_unbound_plan(void) {
    TEST_CASE("executes an unbound forward plan");

    float _Complex in[8] = {csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F),
                            csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F)};
    float _Complex out[8] = {0};
    float max_other = 0.0F;

    fb_fft_plan_t *plan = fb_ffts_plan_c2c_1d(8, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_execute_c2c unbound plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_ffts_execute_c2c(plan, in, out), (int)FB_STATUS_SUCCESS, "fb_ffts_execute_c2c status");
    ASSERT_TRUE(fabsf(crealf(out[0]) - 8.0F) < 1e-5F, "fb_ffts_execute_c2c DC real component");
    ASSERT_TRUE(fabsf(cimagf(out[0])) < 1e-5F, "fb_ffts_execute_c2c DC imaginary component");
    for (int index = 1; index < 8; ++index) {
        float magnitude = cabsf(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-5F, "fb_ffts_execute_c2c suppresses non-DC bins");
    fb_fft_plan_destroy(plan);
}

static void test_overrides_bound_buffers(void) {
    TEST_CASE("overrides previously bound buffers");

    float _Complex bound_in[4] = {0};
    float _Complex bound_out[4] = {csetf(77.0F, -5.0F), csetf(77.0F, -5.0F), csetf(77.0F, -5.0F), csetf(77.0F, -5.0F)};
    float _Complex run_in[4] = {csetf(1.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    float _Complex run_out[4] = {0};

    fb_fft_plan_t *plan = fb_ffts_plan_c2c_1d(4, bound_in, bound_out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_execute_c2c bound plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_ffts_execute_c2c(plan, run_in, run_out), (int)FB_STATUS_SUCCESS,
                  "fb_ffts_execute_c2c with override buffers succeeds");
    for (int index = 0; index < 4; ++index) {
        ASSERT_TRUE(fabsf(crealf(run_out[index]) - 1.0F) < 1e-5F, "override output receives transform result");
        ASSERT_TRUE(fabsf(cimagf(run_out[index])) < 1e-5F, "override output imaginary component is zero");
        ASSERT_TRUE(fabsf(crealf(bound_out[index]) - 77.0F) < 1e-5F, "bound output buffer remains untouched");
        ASSERT_TRUE(fabsf(cimagf(bound_out[index]) + 5.0F) < 1e-5F, "bound output sentinel remains untouched");
    }
    fb_fft_plan_destroy(plan);
}

static void test_rejects_invalid_args(void) {
    TEST_CASE("rejects invalid arguments");

    float _Complex in[4] = {0};
    float _Complex out[4] = {0};
    fb_fft_plan_t *plan = fb_ffts_plan_c2c_1d(4, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);

    ASSERT_EQ_INT((int)fb_ffts_execute_c2c(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_ffts_execute_c2c rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_ffts_execute_c2c invalid-arg plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_ffts_execute_c2c(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_ffts_execute_c2c rejects NULL input");
    ASSERT_EQ_INT((int)fb_ffts_execute_c2c(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_ffts_execute_c2c rejects NULL output");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_ffts_execute_c2c_basic");
    test_executes_unbound_plan();
    test_overrides_bound_buffers();
    test_rejects_invalid_args();
    print_test_summary("fb_ffts_execute_c2c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
