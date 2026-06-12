/*
 * test_fb_ffts_c2c_1d_basic.c - Tests fb_ffts_c2c_1d
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_forward_all_ones(void) {
    TEST_CASE("forward transform of all-ones input");

    float _Complex values[8];
    float max_other = 0.0F;

    for (int index = 0; index < 8; ++index) {
        values[index] = csetf(1.0F, 0.0F);
    }

    ASSERT_EQ_INT((int)fb_ffts_c2c_1d(8, values, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE), (int)FB_STATUS_SUCCESS,
                  "forward c2c call succeeds");
    ASSERT_TRUE(fabsf(crealf(values[0]) - 8.0F) < 1e-5F, "forward DC real component");
    ASSERT_TRUE(fabsf(cimagf(values[0])) < 1e-5F, "forward DC imaginary component");

    for (int index = 1; index < 8; ++index) {
        float magnitude = cabsf(values[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-5F, "forward transform suppresses non-DC bins");
}

static void test_backward_full_normalisation(void) {
    TEST_CASE("backward transform with full normalisation");

    float _Complex values[8] = {csetf(8.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F),
                                csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    float max_error = 0.0F;

    ASSERT_EQ_INT((int)fb_ffts_c2c_1d(8, values, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL), (int)FB_STATUS_SUCCESS,
                  "backward c2c call succeeds");

    for (int index = 0; index < 8; ++index) {
        float real_error = fabsf(crealf(values[index]) - 1.0F);
        float imag_error = fabsf(cimagf(values[index]));
        float total_error = real_error > imag_error ? real_error : imag_error;
        if (total_error > max_error) {
            max_error = total_error;
        }
    }
    ASSERT_TRUE(max_error < 1e-5F, "full normalisation restores a constant signal");
}

static void test_ortho_and_unit_length_boundary(void) {
    TEST_CASE("orthonormal delta spectrum and n=1 boundary");

    float _Complex delta[4] = {csetf(1.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    ASSERT_EQ_INT((int)fb_ffts_c2c_1d(4, delta, FB_FFT_FORWARD, FB_FFT_NORMALISE_ORTHO), (int)FB_STATUS_SUCCESS,
                  "orthonormal forward c2c call succeeds");

    for (int index = 0; index < 4; ++index) {
        ASSERT_TRUE(fabsf(crealf(delta[index]) - 0.5F) < 1e-5F, "orthonormal delta produces 1/sqrt(n) real bins");
        ASSERT_TRUE(fabsf(cimagf(delta[index])) < 1e-5F, "orthonormal delta produces zero imaginary bins");
    }

    float _Complex single[1] = {csetf(2.0F, -3.0F)};
    ASSERT_EQ_INT((int)fb_ffts_c2c_1d(1, single, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE), (int)FB_STATUS_SUCCESS,
                  "n=1 transform succeeds");
    ASSERT_TRUE(fabsf(crealf(single[0]) - 2.0F) < 1e-5F, "n=1 transform preserves the real part");
    ASSERT_TRUE(fabsf(cimagf(single[0]) + 3.0F) < 1e-5F, "n=1 transform preserves the imaginary part");
}

int main(void) {
    TEST_SUITE("fb_ffts_c2c_1d_basic");
    test_forward_all_ones();
    test_backward_full_normalisation();
    test_ortho_and_unit_length_boundary();
    print_test_summary("fb_ffts_c2c_1d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
