/*
 * test_fb_fft_2d_basic.c — 4×4 2D FFT smoke test
 */
#include "fb_fft.h"
#include "test_common.h"
#include "complex_math_builtins.h"


int main(void) {
    printf("=== fb_fft 2D tests ===\n");

    /* 2x2 all-ones: DC = 4, all others = 0 */
    int ny = 2, nx = 2;
    double _Complex x[4];
    double _Complex y[4];
    for (int i = 0; i < ny * nx; ++i) {
        x[i] = (double _Complex)1.0;
    }

    fb_fft_plan_t *plan = fb_fft_plan_c2c_2d(ny, nx, x, y, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    ASSERT_TRUE(plan != NULL, "2D plan non-NULL");

    fb_status_t st = fb_fft_execute(plan);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "2D fft execute status");

    /* DC = ny*nx = 4 */
    ASSERT_EQ_DBL(creal(y[0]), 4.0, 1e-8, "2D FFT DC=4");
    ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1e-8, "2D FFT DC imag=0");

    fb_fft_plan_destroy(plan);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
