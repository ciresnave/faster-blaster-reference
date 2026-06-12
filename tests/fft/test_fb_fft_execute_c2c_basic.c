/*
 * test_fb_fft_execute_c2c_basic.c - Tests fb_fft_execute_c2c
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_executes_unbound_plan(void) {
    TEST_CASE("executes an unbound forward plan");

    double _Complex in[8] = {cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0),
                             cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0)};
    double _Complex out[8] = {0};
    double max_other = 0.0;

    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(8, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_c2c unbound plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, in, out), (int)FB_STATUS_SUCCESS, "fb_fft_execute_c2c status");
    ASSERT_EQ_DBL(creal(out[0]), 8.0, 1e-9, "fb_fft_execute_c2c DC real component");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "fb_fft_execute_c2c DC imaginary component");
    for (int index = 1; index < 8; ++index) {
        double magnitude = cabs(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "fb_fft_execute_c2c suppresses non-DC bins");
    fb_fft_plan_destroy(plan);
}

static void test_overrides_bound_buffers(void) {
    TEST_CASE("overrides previously bound buffers");

    double _Complex bound_in[4] = {0};
    double _Complex bound_out[4] = {cset(77.0, -5.0), cset(77.0, -5.0), cset(77.0, -5.0), cset(77.0, -5.0)};
    double _Complex run_in[4] = {cset(1.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
    double _Complex run_out[4] = {0};

    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(4, bound_in, bound_out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_c2c bound plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, run_in, run_out), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute_c2c with override buffers succeeds");
    for (int index = 0; index < 4; ++index) {
        ASSERT_EQ_DBL(creal(run_out[index]), 1.0, 1e-9, "override output receives transform result");
        ASSERT_EQ_DBL(cimag(run_out[index]), 0.0, 1e-9, "override output imaginary component is zero");
        ASSERT_EQ_DBL(creal(bound_out[index]), 77.0, 1e-9, "bound output buffer remains untouched");
        ASSERT_EQ_DBL(cimag(bound_out[index]), -5.0, 1e-9, "bound output sentinel remains untouched");
    }
    fb_fft_plan_destroy(plan);
}

static void test_rejects_invalid_args(void) {
    TEST_CASE("rejects invalid arguments");

    double _Complex in[4] = {0};
    double _Complex out[4] = {0};
    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(4, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);

    ASSERT_EQ_INT((int)fb_fft_execute_c2c(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_c2c rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_c2c invalid-arg plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_c2c rejects NULL input");
    ASSERT_EQ_INT((int)fb_fft_execute_c2c(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_c2c rejects NULL output");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_execute_c2c_basic");
    test_executes_unbound_plan();
    test_overrides_bound_buffers();
    test_rejects_invalid_args();
    print_test_summary("fb_fft_execute_c2c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
