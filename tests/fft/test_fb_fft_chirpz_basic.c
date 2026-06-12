/*
 * test_fb_fft_chirpz_basic.c - Tests fb_fft_chirpz
 */
#include "fb_fft.h"
#include "test_common.h"

static double _Complex unit_circle_step(int n) {
    const double angle = -2.0 * 3.14159265358979323846 / (double)n;
    return cset(cos(angle), sin(angle));
}

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const double _Complex input[2] = {cset(1.0, 0.0), cset(2.0, 0.0)};
    double _Complex output[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

    fb_status_t status = fb_fft_chirpz(0, 2, unit_circle_step(4), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length input is rejected");

    status = fb_fft_chirpz(2, 0, unit_circle_step(4), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length output is rejected");

    status = fb_fft_chirpz(2, 2, unit_circle_step(4), NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL input buffer is rejected");

    status = fb_fft_chirpz(2, 2, unit_circle_step(4), input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL output buffer is rejected");
}

static void test_dft_equivalent_step(void) {
    TEST_CASE("DFT-equivalent unit-circle step");

    const double _Complex input[4] = {cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0), cset(1.0, 0.0)};
    double _Complex output[4] = {cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
    double max_other = 0.0;

    fb_status_t status = fb_fft_chirpz(4, 4, unit_circle_step(4), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "DFT-equivalent chirp-z transform succeeds");
    ASSERT_EQ_DBL(creal(output[0]), 4.0, 1e-9, "all-ones chirp-z DC real component");
    ASSERT_EQ_DBL(cimag(output[0]), 0.0, 1e-9, "all-ones chirp-z DC imaginary component");

    for (int index = 1; index < 4; ++index) {
        double magnitude = cabs(output[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-9, "all-ones chirp-z suppresses non-DC bins");
}

static void test_single_output_bin_sum(void) {
    TEST_CASE("single output bin equals the signal sum");

    const double _Complex input[3] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0)};
    double _Complex output[1] = {cset(0.0, 0.0)};

    fb_status_t status = fb_fft_chirpz(3, 1, unit_circle_step(5), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "single-bin chirp-z transform succeeds");
    ASSERT_EQ_DBL(creal(output[0]), 6.0, 1e-9, "single-bin chirp-z returns the sample sum");
    ASSERT_EQ_DBL(cimag(output[0]), 0.0, 1e-9, "single-bin chirp-z has zero imaginary component");
}

int main(void) {
    printf("=== fb_fft_chirpz tests ===\n");

    test_invalid_args();
    test_dft_equivalent_step();
    test_single_output_bin_sum();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
