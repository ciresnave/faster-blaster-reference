/*
 * test_fb_ffts_bluestein_r2c_basic.c - Tests fb_ffts_bluestein_r2c
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const float signal[3] = {1.0F, 2.0F, 3.0F};
    float _Complex output[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    fb_status_t status = FB_STATUS_SUCCESS;

    status = fb_ffts_bluestein_r2c(0, signal, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length transform is rejected");

    status = fb_ffts_bluestein_r2c(3, NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL real input is rejected");

    status = fb_ffts_bluestein_r2c(3, signal, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL complex output is rejected");
}

static void test_all_ones_spectrum(void) {
    TEST_CASE("all-ones real input");

    const float signal[3] = {1.0F, 1.0F, 1.0F};
    float _Complex output[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    fb_status_t status = fb_ffts_bluestein_r2c(3, signal, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "Bluestein real-to-complex transform succeeds");
    ASSERT_TRUE(fabsf(crealf(output[0]) - 3.0F) < 1e-5F, "all-ones DC real component");
    ASSERT_TRUE(fabsf(cimagf(output[0])) < 1e-5F, "all-ones DC imaginary component");
    ASSERT_TRUE(cabsf(output[1]) < 1e-5F, "all-ones non-DC bin is zero");
}

static void test_delta_input(void) {
    TEST_CASE("delta input spectrum");

    const float signal[5] = {1.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float _Complex output[3] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    fb_status_t status = fb_ffts_bluestein_r2c(5, signal, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "delta-input transform succeeds");
    for (int index = 0; index < 3; ++index) {
        ASSERT_TRUE(fabsf(crealf(output[index]) - 1.0F) < 1e-5F, "delta input has unit real spectrum");
        ASSERT_TRUE(fabsf(cimagf(output[index])) < 1e-5F, "delta input has zero imaginary spectrum");
    }
}

int main(void) {
    TEST_SUITE("fb_ffts_bluestein_r2c_basic");
    test_invalid_args();
    test_all_ones_spectrum();
    test_delta_input();
    print_test_summary("fb_ffts_bluestein_r2c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
