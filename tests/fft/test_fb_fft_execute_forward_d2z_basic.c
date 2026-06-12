#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_execute_forward_d2z_executes_unbound_plan(void) {
    TEST_CASE("fb_fft_execute_forward_d2z executes an unbound plan");

    double in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[5] = {0};
    double max_error = 0.0;

    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_D2Z, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_forward_d2z plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute_forward_d2z(plan, in, out), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute_forward_d2z status");
    for (int index = 0; index < 5; ++index) {
        double real_error = fabs(creal(out[index]) - 1.0);
        double imag_error = fabs(cimag(out[index]));
        double total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fb_fft_execute_forward_d2z one-sided spectrum");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_forward_d2z_rejects_invalid_args(void) {
    TEST_CASE("fb_fft_execute_forward_d2z rejects invalid arguments");

    double in[8] = {0.0};
    double _Complex out[5] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_D2Z, FB_FFT_PRECISION_DOUBLE);
    fb_fft_plan_t *wrong_plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);

    ASSERT_EQ_INT((int)fb_fft_execute_forward_d2z(NULL, in, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_forward_d2z rejects NULL plan");
    ASSERT_TRUE(plan != NULL, "fb_fft_execute_forward_d2z invalid-arg plan created");
    ASSERT_TRUE(wrong_plan != NULL, "fb_fft_execute_forward_d2z wrong-kind plan created");

    if (plan) {
        ASSERT_EQ_INT((int)fb_fft_execute_forward_d2z(plan, NULL, out), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute_forward_d2z rejects NULL input");
        ASSERT_EQ_INT((int)fb_fft_execute_forward_d2z(plan, in, NULL), (int)FB_STATUS_INVALID_ARG,
                      "fb_fft_execute_forward_d2z rejects NULL output");
        fb_fft_destroy(plan);
    }
    if (wrong_plan) {
        ASSERT_EQ_INT((int)fb_fft_execute_forward_d2z(wrong_plan, in, out), (int)FB_STATUS_NOT_SUPPORTED,
                      "fb_fft_execute_forward_d2z rejects wrong plan kind");
        fb_fft_destroy(wrong_plan);
    }
}

int main(void) {
    TEST_SUITE("fb_fft_execute_forward_d2z_basic");
    test_fb_fft_execute_forward_d2z_executes_unbound_plan();
    test_fb_fft_execute_forward_d2z_rejects_invalid_args();
    print_test_summary("fb_fft_execute_forward_d2z_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
