/*
 * test_fb_fft_set_stride_basic.c - Tests fb_fft_set_stride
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
    return fabsf(crealf(value) - real_part) <= 1e-6F && fabsf(cimagf(value) - imag_part) <= 1e-6F;
}

int main(void) {
    printf("=== fb_fft_set_stride tests ===\n");

    fb_status_t st = fb_fft_set_stride(NULL, 1, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "NULL plan is rejected");

    enum { N = 4, BATCH = 2, STRIDE = 6 };
    const float _Complex sentinel = csetf(99.0F, -7.0F);
    float _Complex padded_in[STRIDE * BATCH];
    float _Complex padded_out[STRIDE * BATCH];
    float _Complex contig_in[N * BATCH];
    float _Complex contig_out[N * BATCH];

    for (int index = 0; index < STRIDE * BATCH; ++index) {
        padded_in[index] = csetf(0.0F, 0.0F);
        padded_out[index] = sentinel;
    }
    padded_in[0] = csetf(1.0F, 0.0F);
    padded_in[STRIDE] = csetf(1.0F, 0.0F);
    padded_in[4] = csetf(3.0F, 0.0F);
    padded_in[5] = csetf(-2.0F, 1.0F);

    fb_fft_plan_t *plan =
        fb_ffts_plan_c2c_1d_batch(N, BATCH, padded_in, 0, padded_out, 0, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "batched plan created");

    if (plan != NULL) {
        st = fb_fft_set_stride(plan, STRIDE, STRIDE);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "explicit padded stride accepted");

        st = fb_fft_execute(plan);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "execution with padded stride succeeds");
        ASSERT_TRUE(spectrum_is_all_ones(padded_out, N), "first batch uses the configured input/output stride");
        ASSERT_TRUE(spectrum_is_all_ones(padded_out + STRIDE, N),
                    "second batch uses the configured input/output stride");
        ASSERT_TRUE(complex_matches(padded_out[4], 99.0F, -7.0F) && complex_matches(padded_out[5], 99.0F, -7.0F) &&
                        complex_matches(padded_out[10], 99.0F, -7.0F) && complex_matches(padded_out[11], 99.0F, -7.0F),
                    "padding slots remain untouched when output stride is overridden");

        for (int index = 0; index < N * BATCH; ++index) {
            contig_in[index] = csetf(0.0F, 0.0F);
            contig_out[index] = sentinel;
        }
        contig_in[0] = csetf(1.0F, 0.0F);
        contig_in[N] = csetf(1.0F, 0.0F);

        st = fb_fft_set_stride(plan, 0, 0);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "zero stride restores the default contiguous layout");

        st = fb_ffts_execute_c2c(plan, contig_in, contig_out);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "execution with default contiguous stride succeeds");
        ASSERT_TRUE(spectrum_is_all_ones(contig_out, N), "first contiguous batch uses the default stride");
        ASSERT_TRUE(spectrum_is_all_ones(contig_out + N, N), "second contiguous batch uses the default stride");

        fb_fft_plan_destroy(plan);
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}