/*
 * test_fb_fft_bluestein_c2c_basic.c - Tests fb_fft_bluestein_c2c
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    double _Complex values[3] = {cset(1.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};

    fb_status_t status = fb_fft_bluestein_c2c(0, values, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length transform is rejected");

    status = fb_fft_bluestein_c2c(3, NULL, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL input buffer is rejected");
}

static void test_forward_all_ones_non_power_of_two(void) {
    TEST_CASE("forward transform of non-power-of-two all-ones input");

    double _Complex values[3] = {cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0)};
    double max_other = 0.0;

    fb_status_t status = fb_fft_bluestein_c2c(3, values, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "Bluestein forward transform succeeds");
    ASSERT_EQ_DBL(creal(values[0]), 3.0, 1e-9, "non-power-of-two DC real component");
    ASSERT_EQ_DBL(cimag(values[0]), 0.0, 1e-9, "non-power-of-two DC imaginary component");

    for (int index = 1; index < 3; ++index) {
        double magnitude = cabs(values[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "non-power-of-two forward transform suppresses non-DC bins");
}

static void test_single_point_boundary(void) {
    TEST_CASE("single-point boundary");

    double _Complex value[1] = {cset(-2.0, 5.0)};

    fb_status_t status = fb_fft_bluestein_c2c(1, value, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "n=1 Bluestein transform succeeds");
    ASSERT_EQ_DBL(creal(value[0]), -2.0, 1e-9, "n=1 transform preserves the real part");
    ASSERT_EQ_DBL(cimag(value[0]), 5.0, 1e-9, "n=1 transform preserves the imaginary part");
}

int main(void) {
    printf("=== fb_fft_bluestein_c2c tests ===\n");

    test_invalid_args();
    test_forward_all_ones_non_power_of_two();
    test_single_point_boundary();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
