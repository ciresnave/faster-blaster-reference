/*
 * test_fb_ffts_bluestein_c2c_basic.c - Tests fb_ffts_bluestein_c2c
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    float _Complex values[3] = {csetf(1.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    fb_status_t status = FB_STATUS_SUCCESS;

    status = fb_ffts_bluestein_c2c(0, values, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length transform is rejected");

    status = fb_ffts_bluestein_c2c(3, NULL, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL input buffer is rejected");
}

static void test_forward_all_ones_non_power_of_two(void) {
    TEST_CASE("forward transform of non-power-of-two all-ones input");

    float _Complex values[3] = {csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F)};
    float max_other = 0.0F;
    fb_status_t status = fb_ffts_bluestein_c2c(3, values, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "Bluestein forward transform succeeds");
    ASSERT_TRUE(fabsf(crealf(values[0]) - 3.0F) < 1e-5F, "non-power-of-two DC real component");
    ASSERT_TRUE(fabsf(cimagf(values[0])) < 1e-5F, "non-power-of-two DC imaginary component");

    for (int index = 1; index < 3; ++index) {
        float magnitude = cabsf(values[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-5F, "non-power-of-two forward transform suppresses non-DC bins");
}

static void test_single_point_boundary(void) {
    TEST_CASE("single-point boundary");

    float _Complex value[1] = {csetf(-2.0F, 5.0F)};
    fb_status_t status = fb_ffts_bluestein_c2c(1, value, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "n=1 Bluestein transform succeeds");
    ASSERT_TRUE(fabsf(crealf(value[0]) + 2.0F) < 1e-5F, "n=1 transform preserves the real part");
    ASSERT_TRUE(fabsf(cimagf(value[0]) - 5.0F) < 1e-5F, "n=1 transform preserves the imaginary part");
}

int main(void) {
    TEST_SUITE("fb_ffts_bluestein_c2c_basic");
    test_invalid_args();
    test_forward_all_ones_non_power_of_two();
    test_single_point_boundary();
    print_test_summary("fb_ffts_bluestein_c2c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
