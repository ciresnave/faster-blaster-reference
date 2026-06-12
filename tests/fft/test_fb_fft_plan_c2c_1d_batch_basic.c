/*
 * test_fb_fft_plan_c2c_1d_batch_basic.c - Tests fb_fft_plan_c2c_1d_batch
 */
#include "fb_fft.h"
#include "test_common.h"

static int spectrum_is_all_ones(const double _Complex *values, int n) {
    for (int index = 0; index < n; ++index) {
        if (fabs(creal(values[index]) - 1.0) > 1e-9 || fabs(cimag(values[index])) > 1e-9) {
            return 0;
        }
    }
    return 1;
}

static int complex_matches(double _Complex value, double real_part, double imag_part) {
    return fabs(creal(value) - real_part) <= 1e-9 && fabs(cimag(value) - imag_part) <= 1e-9;
}

static void test_rejects_invalid_batch_args(void) {
    TEST_CASE("rejects invalid batch arguments");

    ASSERT_TRUE(fb_fft_plan_c2c_1d_batch(4, 0, NULL, 0, NULL, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "zero batch count is rejected");
    ASSERT_TRUE(fb_fft_plan_c2c_1d_batch(4, 2, NULL, -1, NULL, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "negative input stride is rejected");
    ASSERT_TRUE(fb_fft_plan_c2c_1d_batch(4, 2, NULL, 0, NULL, -1, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "negative output stride is rejected");
    ASSERT_TRUE(fb_fft_plan_c2c_1d_batch(0, 2, NULL, 0, NULL, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "invalid transform length is rejected");
}

static void test_executes_with_constructor_strides(void) {
    TEST_CASE("executes using the constructor-supplied strides");

    enum { N = 4, BATCH = 2, STRIDE = 6 };
    const double _Complex sentinel = cset(91.0, -13.0);
    double _Complex padded_in[STRIDE * BATCH];
    double _Complex padded_out[STRIDE * BATCH];

    for (int index = 0; index < STRIDE * BATCH; ++index) {
        padded_in[index] = cset(0.0, 0.0);
        padded_out[index] = sentinel;
    }
    padded_in[0] = cset(1.0, 0.0);
    padded_in[STRIDE] = cset(1.0, 0.0);
    padded_in[4] = cset(-3.0, 0.0);
    padded_in[5] = cset(2.0, 1.0);

    fb_fft_plan_t *plan =
        fb_fft_plan_c2c_1d_batch(N, BATCH, padded_in, STRIDE, padded_out, STRIDE, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan_c2c_1d_batch plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_fft_plan_c2c_1d_batch execute status");
    ASSERT_TRUE(spectrum_is_all_ones(padded_out, N), "first batch uses the constructor input/output stride");
    ASSERT_TRUE(spectrum_is_all_ones(padded_out + STRIDE, N), "second batch uses the constructor input/output stride");
    ASSERT_TRUE(complex_matches(padded_out[4], 91.0, -13.0) && complex_matches(padded_out[5], 91.0, -13.0) &&
                    complex_matches(padded_out[10], 91.0, -13.0) && complex_matches(padded_out[11], 91.0, -13.0),
                "padding slots remain untouched when constructor strides are larger than the transform");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_fft_plan_c2c_1d_batch_basic");
    test_rejects_invalid_batch_args();
    test_executes_with_constructor_strides();
    print_test_summary("fb_fft_plan_c2c_1d_batch_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
