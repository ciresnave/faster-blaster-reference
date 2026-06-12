/*
 * test_fb_ffts_autocorrelation_basic.c - Tests fb_ffts_autocorrelation
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const float signal[3] = {1.0F, 2.0F, 3.0F};
    float result[3] = {0.0F, 0.0F, 0.0F};
    fb_status_t status = FB_STATUS_SUCCESS;

    status = fb_ffts_autocorrelation(0, signal, result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length autocorrelation is rejected");

    status = fb_ffts_autocorrelation(3, NULL, result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL signal is rejected");

    status = fb_ffts_autocorrelation(3, signal, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL result buffer is rejected");
}

static void test_known_sequence(void) {
    TEST_CASE("known autocorrelation sequence");

    const float signal[3] = {1.0F, 2.0F, 3.0F};
    const float expected[3] = {14.0F, 8.0F, 3.0F};
    float result[3] = {0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_ffts_autocorrelation(3, signal, result);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "known autocorrelation succeeds");
    for (int index = 0; index < 3; ++index) {
        ASSERT_TRUE(fabsf(result[index] - expected[index]) < 1e-5F, "known autocorrelation sample matches");
    }
}

static void test_constant_signal(void) {
    TEST_CASE("constant signal triangular autocorrelation");

    const float signal[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    const float expected[4] = {4.0F, 3.0F, 2.0F, 1.0F};
    float result[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_ffts_autocorrelation(4, signal, result);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "constant-signal autocorrelation succeeds");
    for (int index = 0; index < 4; ++index) {
        ASSERT_TRUE(fabsf(result[index] - expected[index]) < 1e-5F, "constant-signal autocorrelation sample matches");
    }
}

int main(void) {
    TEST_SUITE("fb_ffts_autocorrelation_basic");
    test_invalid_args();
    test_known_sequence();
    test_constant_signal();
    print_test_summary("fb_ffts_autocorrelation_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
