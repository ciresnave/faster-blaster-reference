#include "fb_fft.h"
#include "test_common.h"

static void test_fft_c2c_forward_all_ones(void) {
    TEST_CASE("fft_c2c forward all-ones input");

    double _Complex in[8];
    double _Complex out[8] = {0};
    double max_other = 0.0;

    for (int index = 0; index < 8; ++index) {
        in[index] = 1.0;
    }

    fb_fft_plan_t *plan =
        fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fft_c2c forward plan");

    fb_status_t status = fb_fft_execute_forward_c2c(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fft_c2c forward status");
    ASSERT_EQ_DBL(creal(out[0]), 8.0, 1e-9, "fft_c2c forward DC real");
    ASSERT_EQ_DBL(cimag(out[0]), 0.0, 1e-9, "fft_c2c forward DC imag");

    for (int index = 1; index < 8; ++index) {
        double magnitude = cabs(out[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "fft_c2c forward non-DC bins");

    fb_fft_destroy(plan);
}

static void test_fft_c2c_backward_dc_bin(void) {
    TEST_CASE("fft_c2c backward DC bin");

    double _Complex in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[8] = {0};
    double max_error = 0.0;

    fb_fft_plan_t *plan =
        fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fft_c2c backward plan");

    fb_status_t status = fb_fft_execute_backward_c2c(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fft_c2c backward status");

    for (int index = 0; index < 8; ++index) {
        double real_error = fabs(creal(out[index]) - 1.0);
        double imag_error = fabs(cimag(out[index]));
        double total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fft_c2c backward constant output");

    fb_fft_destroy(plan);
}

static void test_fft_c2c_null_plan_rejected(void) {
    TEST_CASE("fft_c2c null plan rejected");

    double _Complex in[1] = {0.0};
    double _Complex out[1] = {0.0};

    fb_status_t status = fb_fft_execute_forward_c2c(NULL, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fft_c2c null plan status");
}

int main(void) {
    printf("=== fft_c2c tests ===\n");

    test_fft_c2c_forward_all_ones();
    test_fft_c2c_backward_dc_bin();
    test_fft_c2c_null_plan_rejected();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
