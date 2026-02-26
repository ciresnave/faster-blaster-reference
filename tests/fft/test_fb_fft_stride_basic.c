/*
 * test_fb_fft_stride_basic.c — Tests fb_fft_set_stride
 */
#include "fb_fft.h"
#include "test_common.h"
#include "complex_math_builtins.h"

int main(void) {
    printf("=== fb_fft set_stride tests ===\n");

    const int N = 8;
    float _Complex in[8];
    float _Complex out[8];

    /* Initialise with impulse at index 0 (DFT of delta = constant 1) */
    for (int i = 0; i < N; ++i) {
        in[i] = (float _Complex)(i == 0 ? 1 : 0);
    }

    fb_fft_plan_t *plan = fb_ffts_plan_c2c_1d(N, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "plan created");

    if (plan) {
        /* Set stride to 1 (identity for contiguous arrays) */
        fb_status_t st = fb_fft_set_stride(plan, 1, 1);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_fft_set_stride returns SUCCESS");

        /* Execute and verify: DFT of delta should give all-1 spectrum */
        fb_fft_execute(plan);
        int all_ones = 1;
        for (int k = 0; k < N; k++) {
            float re = crealf(out[k]);
            float im = cimagf(out[k]);
            if (fabsf(re - 1.0f) > 1e-5f || fabsf(im) > 1e-5f) {
                all_ones = 0;
            }
        }
        ASSERT_TRUE(all_ones, "DFT of delta = constant 1 spectrum");

        fb_fft_plan_destroy(plan);
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
