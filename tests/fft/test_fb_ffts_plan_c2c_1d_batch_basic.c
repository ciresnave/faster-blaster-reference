/*
 * test_fb_ffts_plan_c2c_1d_batch_basic.c - Tests fb_ffts_plan_c2c_1d_batch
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

    ASSERT_TRUE(fb_ffts_plan_c2c_1d_batch(4, 0, NULL, 0, NULL, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "zero batch count is rejected");
    ASSERT_TRUE(fb_ffts_plan_c2c_1d_batch(4, 2, NULL, -1, NULL, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "negative input stride is rejected");
    ASSERT_TRUE(fb_ffts_plan_c2c_1d_batch(4, 2, NULL, 0, NULL, -1, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "negative output stride is rejected");
    ASSERT_TRUE(fb_ffts_plan_c2c_1d_batch(0, 2, NULL, 0, NULL, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE) == NULL,
                "invalid transform length is rejected");
}

static void test_executes_with_constructor_strides(void) {
    TEST_CASE("executes using the constructor-supplied strides");

    enum { N = 4, BATCH = 2, STRIDE = 6 };
    const float _Complex sentinel = csetf(91.0F, -13.0F);
    float _Complex padded_in[STRIDE * BATCH];
    float _Complex padded_out[STRIDE * BATCH];

    for (int index = 0; index < STRIDE * BATCH; ++index) {
        padded_in[index] = csetf(0.0F, 0.0F);
        padded_out[index] = sentinel;
    }
    padded_in[0] = csetf(1.0F, 0.0F);
    padded_in[STRIDE] = csetf(1.0F, 0.0F);
    padded_in[4] = csetf(-3.0F, 0.0F);
    padded_in[5] = csetf(2.0F, 1.0F);

    fb_fft_plan_t *plan =
        fb_ffts_plan_c2c_1d_batch(N, BATCH, padded_in, STRIDE, padded_out, STRIDE, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "fb_ffts_plan_c2c_1d_batch plan created");
    if (!plan) {
        return;
    }

    ASSERT_EQ_INT((int)fb_fft_execute(plan), (int)FB_STATUS_SUCCESS, "fb_ffts_plan_c2c_1d_batch execute status");
    ASSERT_TRUE(spectrum_is_all_ones(padded_out, N), "first batch uses the constructor input/output stride");
    ASSERT_TRUE(spectrum_is_all_ones(padded_out + STRIDE, N), "second batch uses the constructor input/output stride");
    ASSERT_TRUE(complex_matches(padded_out[4], 91.0F, -13.0F) && complex_matches(padded_out[5], 91.0F, -13.0F) &&
                    complex_matches(padded_out[10], 91.0F, -13.0F) && complex_matches(padded_out[11], 91.0F, -13.0F),
                "padding slots remain untouched when constructor strides are larger than the transform");
    fb_fft_plan_destroy(plan);
}

int main(void) {
    TEST_SUITE("fb_ffts_plan_c2c_1d_batch_basic");
    test_rejects_invalid_batch_args();
    test_executes_with_constructor_strides();
    print_test_summary("fb_ffts_plan_c2c_1d_batch_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
