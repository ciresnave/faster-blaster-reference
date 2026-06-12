/*
 * test_fb_fft_convolve_basic.c - Tests fb_fft_convolve
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const double signal[2] = {1.0, 2.0};
    const double kernel[2] = {1.0, 0.0};
    double output[3] = {0.0, 0.0, 0.0};

    fb_status_t status = fb_fft_convolve(0, signal, 2, kernel, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length signal is rejected");

    status = fb_fft_convolve(2, signal, 0, kernel, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length kernel is rejected");

    status = fb_fft_convolve(2, signal, 2, kernel, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL output is rejected");
}

static void test_known_convolution(void) {
    TEST_CASE("known convolution result");

    const double signal[2] = {1.0, 2.0};
    const double kernel[3] = {3.0, 4.0, 5.0};
    const double expected[4] = {3.0, 10.0, 13.0, 10.0};
    double output[4] = {0.0, 0.0, 0.0, 0.0};

    fb_status_t status = fb_fft_convolve(2, signal, 3, kernel, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "known convolution succeeds");

    for (int index = 0; index < 4; ++index) {
        ASSERT_EQ_DBL(output[index], expected[index], 1e-9, "known convolution sample matches");
    }
}

static void test_unit_impulse_kernel(void) {
    TEST_CASE("unit impulse kernel preserves the signal");

    const double signal[3] = {-1.0, 0.5, 2.0};
    const double kernel[1] = {1.0};
    double output[3] = {0.0, 0.0, 0.0};

    fb_status_t status = fb_fft_convolve(3, signal, 1, kernel, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "impulse-kernel convolution succeeds");

    for (int index = 0; index < 3; ++index) {
        ASSERT_EQ_DBL(output[index], signal[index], 1e-9, "impulse kernel leaves the signal unchanged");
    }
}

int main(void) {
    printf("=== fb_fft_convolve tests ===\n");

    test_invalid_args();
    test_known_convolution();
    test_unit_impulse_kernel();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
