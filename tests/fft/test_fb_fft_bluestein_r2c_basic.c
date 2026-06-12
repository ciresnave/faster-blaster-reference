/*
 * test_fb_fft_bluestein_r2c_basic.c - Tests fb_fft_bluestein_r2c
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const double signal[3] = {1.0, 2.0, 3.0};
    double _Complex output[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

    fb_status_t status = fb_fft_bluestein_r2c(0, signal, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length transform is rejected");

    status = fb_fft_bluestein_r2c(3, NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL real input is rejected");

    status = fb_fft_bluestein_r2c(3, signal, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL complex output is rejected");
}

static void test_all_ones_spectrum(void) {
    TEST_CASE("all-ones real input");

    const double signal[3] = {1.0, 1.0, 1.0};
    double _Complex output[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

    fb_status_t status = fb_fft_bluestein_r2c(3, signal, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "Bluestein real-to-complex transform succeeds");
    ASSERT_EQ_DBL(creal(output[0]), 3.0, 1e-9, "all-ones DC real component");
    ASSERT_EQ_DBL(cimag(output[0]), 0.0, 1e-9, "all-ones DC imaginary component");
    ASSERT_TRUE(cabs(output[1]) < 1e-9, "all-ones non-DC bin is zero");
}

static void test_delta_input(void) {
    TEST_CASE("delta input spectrum");

    const double signal[5] = {1.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex output[3] = {cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};

    fb_status_t status = fb_fft_bluestein_r2c(5, signal, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "delta-input transform succeeds");

    for (int index = 0; index < 3; ++index) {
        ASSERT_EQ_DBL(creal(output[index]), 1.0, 1e-9, "delta input has unit real spectrum");
        ASSERT_EQ_DBL(cimag(output[index]), 0.0, 1e-9, "delta input has zero imaginary spectrum");
    }
}

int main(void) {
    printf("=== fb_fft_bluestein_r2c tests ===\n");

    test_invalid_args();
    test_all_ones_spectrum();
    test_delta_input();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
