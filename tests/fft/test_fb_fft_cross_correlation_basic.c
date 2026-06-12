/*
 * test_fb_fft_cross_correlation_basic.c - Tests fb_fft_cross_correlation
 */
#include "fb_fft.h"
#include "test_common.h"

static void test_invalid_args(void) {
    TEST_CASE("invalid arguments");

    const double x[3] = {1.0, 2.0, 3.0};
    const double y[3] = {4.0, 5.0, 6.0};
    double result[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_fft_cross_correlation(0, x, y, result), (int)FB_STATUS_INVALID_ARG,
                  "zero-length cross-correlation is rejected");
    ASSERT_EQ_INT((int)fb_fft_cross_correlation(3, NULL, y, result), (int)FB_STATUS_INVALID_ARG,
                  "NULL x input is rejected");
    ASSERT_EQ_INT((int)fb_fft_cross_correlation(3, x, NULL, result), (int)FB_STATUS_INVALID_ARG,
                  "NULL y input is rejected");
    ASSERT_EQ_INT((int)fb_fft_cross_correlation(3, x, y, NULL), (int)FB_STATUS_INVALID_ARG,
                  "NULL result buffer is rejected");
}

static void test_known_sequence(void) {
    TEST_CASE("known cross-correlation sequence");

    const double x[3] = {1.0, 2.0, 3.0};
    const double y[3] = {4.0, 5.0, 6.0};
    const double expected[3] = {32.0, 17.0, 6.0};
    double result[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_fft_cross_correlation(3, x, y, result), (int)FB_STATUS_SUCCESS,
                  "known cross-correlation succeeds");
    for (int index = 0; index < 3; ++index) {
        ASSERT_EQ_DBL(result[index], expected[index], 1e-9, "known cross-correlation sample matches");
    }
}

static void test_self_correlation_matches_expected(void) {
    TEST_CASE("self-correlation matches the expected tail sums");

    const double x[3] = {1.0, 2.0, 3.0};
    const double expected[3] = {14.0, 8.0, 3.0};
    double result[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_fft_cross_correlation(3, x, x, result), (int)FB_STATUS_SUCCESS,
                  "self cross-correlation succeeds");
    for (int index = 0; index < 3; ++index) {
        ASSERT_EQ_DBL(result[index], expected[index], 1e-9, "self cross-correlation sample matches");
    }
}

int main(void) {
    TEST_SUITE("fb_fft_cross_correlation_basic");
    test_invalid_args();
    test_known_sequence();
    test_self_correlation_matches_expected();
    print_test_summary("fb_fft_cross_correlation_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
