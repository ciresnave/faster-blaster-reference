/*
 * test_fb_ffts_chirpz_basic.c - Tests fb_ffts_chirpz
 */
#include "fb_fft.h"
#include "test_common.h"

static float _Complex unit_circle_stepf(int n) {
    const float angle = -2.0F * 3.14159265358979323846F / (float)n;
    return csetf(cosf(angle), sinf(angle));
}

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const float _Complex input[2] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F)};
    float _Complex output[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

    fb_status_t status = fb_ffts_chirpz(0, 2, unit_circle_stepf(4), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length input is rejected");

    status = fb_ffts_chirpz(2, 0, unit_circle_stepf(4), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length output is rejected");

    status = fb_ffts_chirpz(2, 2, unit_circle_stepf(4), NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL input buffer is rejected");

    status = fb_ffts_chirpz(2, 2, unit_circle_stepf(4), input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL output buffer is rejected");
}

static void test_dft_equivalent_step(void) {
    TEST_CASE("DFT-equivalent unit-circle step");

    const float _Complex input[4] = {csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F), csetf(1.0F, 0.0F)};
    float _Complex output[4] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
    float max_other = 0.0F;

    fb_status_t status = fb_ffts_chirpz(4, 4, unit_circle_stepf(4), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "DFT-equivalent chirp-z transform succeeds");
    ASSERT_TRUE(fabsf(crealf(output[0]) - 4.0F) < 1e-5F, "all-ones chirp-z DC real component");
    ASSERT_TRUE(fabsf(cimagf(output[0])) < 1e-5F, "all-ones chirp-z DC imaginary component");

    for (int index = 1; index < 4; ++index) {
        float magnitude = cabsf(output[index]);
        if (magnitude > max_other) {
            max_other = magnitude;
        }
    }
    ASSERT_TRUE(max_other < 1e-5F, "all-ones chirp-z suppresses non-DC bins");
}

static void test_single_output_bin_sum(void) {
    TEST_CASE("single output bin equals the signal sum");

    const float _Complex input[3] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(3.0F, 0.0F)};
    float _Complex output[1] = {csetf(0.0F, 0.0F)};

    fb_status_t status = fb_ffts_chirpz(3, 1, unit_circle_stepf(5), input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "single-bin chirp-z transform succeeds");
    ASSERT_TRUE(fabsf(crealf(output[0]) - 6.0F) < 1e-5F, "single-bin chirp-z returns the sample sum");
    ASSERT_TRUE(fabsf(cimagf(output[0])) < 1e-5F, "single-bin chirp-z has zero imaginary component");
}

int main(void) {
    TEST_SUITE("fb_ffts_chirpz_basic");
    test_invalid_args();
    test_dft_equivalent_step();
    test_single_output_bin_sum();
    print_test_summary("fb_ffts_chirpz_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
