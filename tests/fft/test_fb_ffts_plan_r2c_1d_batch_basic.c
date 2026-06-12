/*
 * test_fb_ffts_plan_r2c_1d_batch_basic.c - Tests fb_ffts_plan_r2c_1d_batch
 */
#include "fb_fft.h"
#include "test_common.h"

static int spectrum_is_all_ones(const float _Complex *values, int n) {
    for (int index = 0; index < n; ++index) {
        if (fabsf(crealf(values[index]) - 1.0F) > 1e-5F || fabsf(cimagf(values[index])) > 1e-5F) {
            return 0;
        }
    }
    return 1;
}

static int complex_matches(float _Complex value, float real_part, float imag_part) {
    return fabsf(crealf(value) - real_part) <= 1e-5F && fabsf(cimagf(value) - imag_part) <= 1e-5F;
}

static void test_rejects_invalid_batch_args(void) {
    TEST_CASE("rejects invalid batch arguments");

    ASSERT_TRUE(fb_ffts_plan_r2c_1d_batch(4, 0, NULL, 0, NULL, 0, FB_FFT_ESTIMATE) == NULL,
                "zero batch count is rejected");
    ASSERT_TRUE(fb_ffts_plan_r2c_1d_batch(4, 2, NULL, -1, NULL, 0, FB_FFT_ESTIMATE) == NULL,
                "negative input stride is rejected");
    ASSERT_TRUE(fb_ffts_plan_r2c_1d_batch(4, 2, NULL, 0, NULL, -1, FB_FFT_ESTIMATE) == NULL,
                "negative output stride is rejected");
    ASSERT_TRUE(fb_ffts_plan_r2c_1d_batch(0, 2, NULL, 0, NULL, 0, FB_FFT_ESTIMATE) == NULL,
                "invalid transform length is rejected");
}

static void test_executes_with_constructor_strides(void) {
    TEST_CASE("executes using the constructor-supplied strides");

    enum { N = 4, OUT_N = 3, BATCH = 2, IN_STRIDE = 6, OUT_STRIDE = 5 };
    const float _Complex sentinel = csetf(91.0F, -13.0F);
    float padded_in[IN_STRIDE * BATCH];
    float _Complex padded_out[OUT_STRIDE * BATCH];

    for (int index = 0; index < IN_STRIDE * BATCH; ++index) {
        padded_in[index] = 0.0F;
    }
    for (int index = 0; index < OUT_STRIDE * BATCH; ++index) {
        padded_out[index] = sentinel;
    }

    padded_in[0] = 1.0F;
    padded_in[IN_STRIDE] = 1.0F;
    padded_in[4] = -3.0F;
    padded_in[5] = 2.0F;
    padded_in[IN_STRIDE + 4] = -7.0F;
    padded_in[IN_STRIDE + 5] = 4.0F;

    fb_fft_plan_t *plan =
        fb_ffts_plan_r2c_1d_batch(N, BATCH, padded_in, IN_STRIDE, padded_out, OUT_STRIDE, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_r2c_1d_batch plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_ffts_plan_r2c_1d_batch execute status");
    ASSERT_TRUE(spectrum_is_all_ones(padded_out, OUT_N), "first batch uses the constructor input/output stride");
    ASSERT_TRUE(spectrum_is_all_ones(padded_out + OUT_STRIDE, OUT_N),
                "second batch uses the constructor input/output stride");
    ASSERT_TRUE(complex_matches(padded_out[3], 91.0F, -13.0F) && complex_matches(padded_out[4], 91.0F, -13.0F) &&
                    complex_matches(padded_out[8], 91.0F, -13.0F) && complex_matches(padded_out[9], 91.0F, -13.0F),
                "padding slots remain untouched when constructor strides are larger than the transform");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_ffts_plan_r2c_1d_batch_basic");
    test_rejects_invalid_batch_args();
    test_executes_with_constructor_strides();
    print_test_summary("fb_ffts_plan_r2c_1d_batch_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
