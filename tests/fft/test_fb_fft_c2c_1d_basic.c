/*
 * test_fb_fft_c2c_1d_basic.c - Tests fb_fft_c2c_1d
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_forward_all_ones(void) {
    TEST_CASE("forward transform of all-ones input");

    double _Complex values[8];
    double max_other = 0.0;

    for (int index = 0; index < 8; ++index) {
        values[index] = cset(1.0, 0.0);
    }

    fb_status_t status = fb_fft_c2c_1d(8, values, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "forward c2c call succeeds");
    ASSERT_EQ_DBL(creal(values[0]), 8.0, 1e-9, "forward DC real component");
    ASSERT_EQ_DBL(cimag(values[0]), 0.0, 1e-9, "forward DC imaginary component");

    for (int index = 1; index < 8; ++index) {
        double magnitude = cabs(values[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "forward transform suppresses non-DC bins");
}

static void test_backward_full_normalisation(void) {
    TEST_CASE("backward transform with full normalisation");

    double _Complex values[8] = {cset(8.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0),
                                 cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
    double max_error = 0.0;

    fb_status_t status = fb_fft_c2c_1d(8, values, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "backward c2c call succeeds");

    for (int index = 0; index < 8; ++index) {
        double real_error = fabs(creal(values[index]) - 1.0);
        double imag_error = fabs(cimag(values[index]));
        double total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-9, "full normalisation restores a constant signal");
}

static void test_ortho_and_unit_length_boundary(void) {
    TEST_CASE("orthonormal delta spectrum and n=1 boundary");

    double _Complex delta[4] = {cset(1.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
    fb_status_t status = fb_fft_c2c_1d(4, delta, FB_FFT_FORWARD, FB_FFT_NORMALISE_ORTHO);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "orthonormal forward c2c call succeeds");

    for (int index = 0; index < 4; ++index) {
        ASSERT_EQ_DBL(creal(delta[index]), 0.5, 1e-9, "orthonormal delta produces 1/sqrt(n) real bins");
        ASSERT_EQ_DBL(cimag(delta[index]), 0.0, 1e-9, "orthonormal delta produces zero imaginary bins");
    }

    double _Complex single[1] = {cset(2.0, -3.0)};
    status = fb_fft_c2c_1d(1, single, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "n=1 transform succeeds");
    ASSERT_EQ_DBL(creal(single[0]), 2.0, 1e-9, "n=1 transform preserves the real part");
    ASSERT_EQ_DBL(cimag(single[0]), -3.0, 1e-9, "n=1 transform preserves the imaginary part");
}

int main(void) {
    printf("=== fb_fft_c2c_1d tests ===\n");

    test_forward_all_ones();
    test_backward_full_normalisation();
    test_ortho_and_unit_length_boundary();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
