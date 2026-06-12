#include "fb_fft.h"
#include "test_common.h"

static void test_fft_c2r_dc_only_spectrum(void) {
    TEST_CASE("fft_c2r DC-only spectrum");

    double _Complex in[5] = {8.0, 0.0, 0.0, 0.0, 0.0};
    double out[8] = {0.0};
    double max_error = 0.0;

    fb_fft_plan_t *plan =
        fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2R, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fft_c2r plan");

    fb_status_t status = fb_fft_execute_backward_c2r(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fft_c2r status");

    for (int index = 0; index < 8; ++index) {
        double error = fabs(out[index] - 1.0);
        if (error > max_error) {
            max_error = error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "fft_c2r constant output");

    fb_fft_destroy(plan);
}

static void test_fft_c2r_null_output_rejected(void) {
    TEST_CASE("fft_c2r null output rejected");

    double _Complex in[5] = {8.0, 0.0, 0.0, 0.0, 0.0};
    fb_fft_plan_t *plan =
        fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2R, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fft_c2r null-output plan");

    fb_status_t status = fb_fft_execute_backward_c2r(plan, in, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fft_c2r null output status");

    fb_fft_destroy(plan);
}

int main(void) {
    printf("=== fft_c2r tests ===\n");

    test_fft_c2r_dc_only_spectrum();
    test_fft_c2r_null_output_rejected();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
