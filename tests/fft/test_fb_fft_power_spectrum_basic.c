/*
 * test_fb_fft_power_spectrum_basic.c - Tests fb_fft_power_spectrum
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_power_spectrum_of_impulse_is_flat(void) {
    TEST_CASE("fb_fft_power_spectrum computes a flat spectrum for an impulse");

    const double x[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double power[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_fft_power_spectrum(8, x, power), (int)FB_STATUS_SUCCESS,
                  "fb_fft_power_spectrum impulse status");
    for (int index = 0; index < 5; ++index) {
        ASSERT_EQ_DBL(power[index], 1.0, 1e-9, "fb_fft_power_spectrum impulse bin");
    }
}

static void test_fb_fft_power_spectrum_of_constant_signal_is_dc_only(void) {
    TEST_CASE("fb_fft_power_spectrum isolates DC energy for a constant signal");

    const double x[4] = {1.0, 1.0, 1.0, 1.0};
    double power[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_fft_power_spectrum(4, x, power), (int)FB_STATUS_SUCCESS,
                  "fb_fft_power_spectrum constant-signal status");
    ASSERT_EQ_DBL(power[0], 16.0, 1e-9, "fb_fft_power_spectrum constant-signal DC bin");
    ASSERT_EQ_DBL(power[1], 0.0, 1e-9, "fb_fft_power_spectrum constant-signal first harmonic");
    ASSERT_EQ_DBL(power[2], 0.0, 1e-9, "fb_fft_power_spectrum constant-signal Nyquist bin");
}

static void test_fb_fft_power_spectrum_handles_unit_length_input(void) {
    TEST_CASE("fb_fft_power_spectrum handles unit-length input");

    const double x[1] = {3.0};
    double power[1] = {0.0};

    ASSERT_EQ_INT((int)fb_fft_power_spectrum(1, x, power), (int)FB_STATUS_SUCCESS,
                  "fb_fft_power_spectrum unit-length status");
    ASSERT_EQ_DBL(power[0], 9.0, 1e-9, "fb_fft_power_spectrum unit-length power");
}

int main(void) {
    TEST_SUITE("fb_fft_power_spectrum_basic");
    test_fb_fft_power_spectrum_of_impulse_is_flat();
    test_fb_fft_power_spectrum_of_constant_signal_is_dc_only();
    test_fb_fft_power_spectrum_handles_unit_length_input();
    print_test_summary("fb_fft_power_spectrum_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
