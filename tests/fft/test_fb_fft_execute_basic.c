#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_execute_runs_bound_plan(void) {
    TEST_CASE("fb_fft_execute runs a bound plan");

    double _Complex in[8];
    double _Complex out[8] = {0};

    for (int index = 0; index < 8; ++index) {
        in[index] = 1.0;
    }

    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(8, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute bound plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute bound plan status");
    ASSERT_EQ_DBL(creal(out[0]), 8.0, 1e-9, "fb_fft_execute DC real");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_execute_rejects_invalid_args(void) {
    TEST_CASE("fb_fft_execute rejects invalid arguments");

    fb_fft_plan_t *c2c_plan = fb_fft_plan_c2c_1d(8, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    fb_fft_plan_t *r2c_plan = fb_fft_plan_r2c_1d(8, NULL, NULL, FB_FFT_ESTIMATE);

    ASSERT_EQ_INT((int)fb_fft_execute(NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute rejects NULL plan");
    ASSERT_TRUE(c2c_plan != NULL, "fb_fft_execute unbound c2c plan created");
    ASSERT_TRUE(r2c_plan != NULL, "fb_fft_execute unbound r2c plan created");

    if (c2c_plan) {
        ASSERT_EQ_INT((int)fb_fft_execute(c2c_plan), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute rejects unbound c2c plan");
        fb_fft_plan_destroy(c2c_plan);
    }
    if (r2c_plan) {
        ASSERT_EQ_INT((int)fb_fft_execute(r2c_plan), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute rejects unbound r2c plan");
        fb_fft_plan_destroy(r2c_plan);
    }
}

int main(void) {
    TEST_SUITE("fb_fft_execute_basic");
    test_fb_fft_execute_runs_bound_plan();
    test_fb_fft_execute_rejects_invalid_args();
    print_test_summary("fb_fft_execute_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}