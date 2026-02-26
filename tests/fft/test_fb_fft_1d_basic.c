/*
 * test_fb_fft_1d_basic.c — 8-point FFT: output[0] = sum(input)
 */
#include "fb_fft.h"
#include "test_common.h"
#include "complex_math_builtins.h"


int main(void) {
    printf("=== fb_fft 1D tests ===\n");

    /* 8-point FFT of all-ones: output[0] = 8, others = 0 */
    int fft_n = 8;
    double _Complex x[8];
    double _Complex y[8];
    for (int i = 0; i < fft_n; ++i)
        x[i] = (double _Complex)1.0;

    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(fft_n, x, y, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "plan non-NULL");

    fb_status_t st = fb_fft_execute(plan);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fft execute status");

    /* DC component = sum = fft_n */
    ASSERT_EQ_DBL(creal(y[0]), (double)fft_n, 1e-8, "FFT[0].re = N");
    ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1e-8, "FFT[0].im = 0");

    /* All other bins should be ~0 */
    double max_other = 0.0;
    for (int i = 1; i < fft_n; ++i) {
        double mag = cabs(y[i]);
        if (mag > max_other) {
            max_other = mag;
        }
    }
    ASSERT_TRUE(max_other < 1e-7, "All other bins ~0");

    fb_fft_plan_destroy(plan);

    /* next_fast_size */
    ASSERT_EQ_INT(fb_fft_next_fast_size(1), 1, "next_fast(1)=1");
    ASSERT_EQ_INT(fb_fft_next_fast_size(7), 8, "next_fast(7)=8");
    ASSERT_EQ_INT(fb_fft_next_fast_size(8), 8, "next_fast(8)=8");
    ASSERT_EQ_INT(fb_fft_next_fast_size(9), 16, "next_fast(9)=16");
    ASSERT_EQ_INT(fb_fft_next_fast_size(100), 128, "next_fast(100)=128");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
