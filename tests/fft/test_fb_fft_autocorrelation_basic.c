/*
 * test_fb_fft_autocorrelation_basic.c - Tests fb_fft_autocorrelation
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const double signal[3] = {1.0, 2.0, 3.0};
    double result[3] = {0.0, 0.0, 0.0};

    fb_status_t status = fb_fft_autocorrelation(0, signal, result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "zero-length autocorrelation is rejected");

    status = fb_fft_autocorrelation(3, NULL, result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL signal is rejected");

    status = fb_fft_autocorrelation(3, signal, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "NULL result buffer is rejected");
}

static void test_known_sequence(void) {
    TEST_CASE("known autocorrelation sequence");

    const double signal[3] = {1.0, 2.0, 3.0};
    const double expected[3] = {14.0, 8.0, 3.0};
    double result[3] = {0.0, 0.0, 0.0};

    fb_status_t status = fb_fft_autocorrelation(3, signal, result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "known autocorrelation succeeds");

    for (int index = 0; index < 3; ++index) {
        ASSERT_EQ_DBL(result[index], expected[index], 1e-9, "known autocorrelation sample matches");
    }
}

static void test_constant_signal(void) {
    TEST_CASE("constant signal triangular autocorrelation");

    const double signal[4] = {1.0, 1.0, 1.0, 1.0};
    const double expected[4] = {4.0, 3.0, 2.0, 1.0};
    double result[4] = {0.0, 0.0, 0.0, 0.0};

    fb_status_t status = fb_fft_autocorrelation(4, signal, result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "constant-signal autocorrelation succeeds");

    for (int index = 0; index < 4; ++index) {
        ASSERT_EQ_DBL(result[index], expected[index], 1e-9, "constant-signal autocorrelation sample matches");
    }
}

int main(void) {
    printf("=== fb_fft_autocorrelation tests ===\n");

    test_invalid_args();
    test_known_sequence();
    test_constant_signal();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
