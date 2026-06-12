#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_execute_round_trip_d2z2d_restores_input(void) {
    TEST_CASE("fb_fft_execute_round_trip_d2z2d restores the original real input");

    double in[8] = {1.0, 2.0, 3.0, 4.0, 2.0, 1.0, 0.0, 1.0};
    double out[8] = {0.0};

    ASSERT_EQ_INT((int)fb_fft_execute_round_trip_d2z2d(8, in, out), (int)FB_STATUS_SUCCESS,
                  "fb_fft_execute_round_trip_d2z2d status");
    for (int index = 0; index < 8; ++index) {
        ASSERT_EQ_DBL(out[index], in[index], 1e-9, "fb_fft_execute_round_trip_d2z2d output matches input");
    }
}

static void test_fb_fft_execute_round_trip_d2z2d_invalid_args(void) {
    TEST_CASE("fb_fft_execute_round_trip_d2z2d rejects invalid arguments");

    double values[2] = {1.0, 2.0};

    ASSERT_EQ_INT((int)fb_fft_execute_round_trip_d2z2d(0, values, values), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_round_trip_d2z2d rejects zero length");
    ASSERT_EQ_INT((int)fb_fft_execute_round_trip_d2z2d(2, NULL, values), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_round_trip_d2z2d rejects NULL input");
    ASSERT_EQ_INT((int)fb_fft_execute_round_trip_d2z2d(2, values, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_fft_execute_round_trip_d2z2d rejects NULL output");
}

int main(void) {
    TEST_SUITE("fb_fft_execute_round_trip_d2z2d_basic");
    test_fb_fft_execute_round_trip_d2z2d_restores_input();
    test_fb_fft_execute_round_trip_d2z2d_invalid_args();
    print_test_summary("fb_fft_execute_round_trip_d2z2d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}