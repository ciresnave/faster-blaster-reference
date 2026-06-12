/*
 * test_fb_ffts_convolve_basic.c - Tests fb_ffts_convolve
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const float signal[2] = {1.0F, 2.0F};
    const float kernel[2] = {1.0F, 0.0F};
    float output[3] = {0.0F, 0.0F, 0.0F};
    fb_status_t status = FB_STATUS_SUCCESS;

    status = fb_ffts_convolve(0, signal, 2, kernel, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length signal is rejected");

    status = fb_ffts_convolve(2, signal, 0, kernel, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length kernel is rejected");

    status = fb_ffts_convolve(2, signal, 2, kernel, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL output is rejected");
}

static void test_known_convolution(void) {
    TEST_CASE("known convolution result");

    const float signal[2] = {1.0F, 2.0F};
    const float kernel[3] = {3.0F, 4.0F, 5.0F};
    const float expected[4] = {3.0F, 10.0F, 13.0F, 10.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_ffts_convolve(2, signal, 3, kernel, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "known convolution succeeds");
    for (int index = 0; index < 4; ++index) {
        ASSERT_TRUE(fabsf(output[index] - expected[index]) < 1e-5F, "known convolution sample matches");
    }
}

static void test_unit_impulse_kernel(void) {
    TEST_CASE("unit impulse kernel preserves the signal");

    const float signal[3] = {-1.0F, 0.5F, 2.0F};
    const float kernel[1] = {1.0F};
    float output[3] = {0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_ffts_convolve(3, signal, 1, kernel, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "impulse-kernel convolution succeeds");
    for (int index = 0; index < 3; ++index) {
        ASSERT_TRUE(fabsf(output[index] - signal[index]) < 1e-5F, "impulse kernel leaves the signal unchanged");
    }
}

int main(void) {
    TEST_SUITE("fb_ffts_convolve_basic");
    test_invalid_args();
    test_known_convolution();
    test_unit_impulse_kernel();
    print_test_summary("fb_ffts_convolve_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
