#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_execute_r2c_executes_unbound_plan(void) {
    TEST_CASE("fb_fft_execute_r2c executes an unbound plan with override arrays");

    double in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[5] = {0};
    double max_error = 0.0;

    fb_fft_plan_t *plan = fb_fft_plan_r2c_1d(8, NULL, NULL, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_r2c plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_r2c(plan, in, out), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute_r2c status");
    for (int index = 0; index < 5; ++index) {
        double real_error = fabs(creal(out[index]) - 1.0);
        double imag_error = fabs(cimag(out[index]));
        double total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fb_fft_execute_r2c one-sided spectrum");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_execute_r2c_rejects_invalid_args(void) {
    TEST_CASE("fb_fft_execute_r2c rejects invalid arguments");

    double in[8] = {0.0};
    double _Complex out[5] = {0};
    fb_fft_plan_t *plan = fb_fft_plan_r2c_1d(8, NULL, NULL, FB_FFT_ESTIMATE);

    ASSERT_EQ_INT((int)fb_fft_execute_r2c(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_r2c rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_r2c invalid-arg plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_r2c(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_r2c rejects NULL input");
    ASSERT_EQ_INT((int)fb_fft_execute_r2c(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_r2c rejects NULL output");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_execute_r2c_basic");
    test_fb_fft_execute_r2c_executes_unbound_plan();
    test_fb_fft_execute_r2c_rejects_invalid_args();
    print_test_summary("fb_fft_execute_r2c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
