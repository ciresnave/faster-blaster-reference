#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_estimate_workspace_1d_returns_expected_sizes(void) {
    TEST_CASE("fb_fft_estimate_workspace_1d returns padded workspace sizes");

    size_t single_bytes = 0;
    size_t double_bytes = 0;

    ASSERT_EQ_INT((int)fb_fft_estimate_workspace_1d(13, FB_FFT_PRECISION_SINGLE, &single_bytes),
                  (int)FB_STATUS_SUCCESS, "fb_fft_estimate_workspace_1d single status");
    ASSERT_EQ_INT((int)fb_fft_estimate_workspace_1d(13, FB_FFT_PRECISION_DOUBLE, &double_bytes),
                  (int)FB_STATUS_SUCCESS, "fb_fft_estimate_workspace_1d double status");
    ASSERT_EQ_INT((int)single_bytes, (int)(16 * sizeof(float _Complex)),
                  "fb_fft_estimate_workspace_1d single bytes");
    ASSERT_EQ_INT((int)double_bytes, (int)(16 * sizeof(double _Complex)),
                  "fb_fft_estimate_workspace_1d double bytes");
}

static void test_fb_fft_estimate_workspace_1d_invalid_args(void) {
    TEST_CASE("fb_fft_estimate_workspace_1d rejects invalid arguments");

    size_t bytes = 0;

    ASSERT_EQ_INT((int)fb_fft_estimate_workspace_1d(0, FB_FFT_PRECISION_DOUBLE, &bytes),
                  (int)FB_STATUS_INVALID_ARG, "fb_fft_estimate_workspace_1d rejects zero length");
    ASSERT_EQ_INT((int)fb_fft_estimate_workspace_1d(8, FB_FFT_PRECISION_DOUBLE, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_fft_estimate_workspace_1d rejects NULL output");
}

int main(void) {
    TEST_SUITE("fb_fft_estimate_workspace_1d_basic");
    test_fb_fft_estimate_workspace_1d_returns_expected_sizes();
    test_fb_fft_estimate_workspace_1d_invalid_args();
    print_test_summary("fb_fft_estimate_workspace_1d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}