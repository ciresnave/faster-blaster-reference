#include "fb_fft.h"
#include "test_common.h"

static void test_fft_d2z_impulse_input(void) {
    TEST_CASE("fft_d2z impulse input");

    double in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[5] = {0};
    double max_error = 0.0;

    fb_fft_plan_t *plan =
        fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_D2Z, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fft_d2z plan");

    fb_status_t status = fb_fft_execute_forward_d2z(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fft_d2z status");

    for (int index = 0; index < 5; ++index) {
        double real_error = fabs(creal(out[index]) - 1.0);
        double imag_error = fabs(cimag(out[index]));
        double total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fft_d2z one-sided spectrum");

    fb_fft_destroy(plan);
}

static void test_fft_d2z_null_input_rejected(void) {
    TEST_CASE("fft_d2z null input rejected");

    double _Complex out[5] = {0};
    fb_fft_plan_t *plan =
        fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_D2Z, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fft_d2z null-input plan");

    fb_status_t status = fb_fft_execute_forward_d2z(plan, NULL, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fft_d2z null input status");

    fb_fft_destroy(plan);
}

int main(void) {
    printf("=== fft_d2z tests ===\n");

    test_fft_d2z_impulse_input();
    test_fft_d2z_null_input_rejected();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
