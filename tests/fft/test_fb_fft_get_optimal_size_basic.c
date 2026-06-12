#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_get_optimal_size_rounds_up_to_fast_size(void) {
    TEST_CASE("fb_fft_get_optimal_size rounds up non-power-of-two sizes");

    ASSERT_EQ_INT(fb_fft_get_optimal_size(13), 16, "fb_fft_get_optimal_size(13)");
}

static void test_fb_fft_get_optimal_size_preserves_fast_sizes(void) {
    TEST_CASE("fb_fft_get_optimal_size preserves existing fast sizes");

    ASSERT_EQ_INT(fb_fft_get_optimal_size(16), 16, "fb_fft_get_optimal_size(16)");
    ASSERT_EQ_INT(fb_fft_get_optimal_size(1), 1, "fb_fft_get_optimal_size(1)");
}

int main(void) {
    TEST_SUITE("fb_fft_get_optimal_size_basic");
    test_fb_fft_get_optimal_size_rounds_up_to_fast_size();
    test_fb_fft_get_optimal_size_preserves_fast_sizes();
    print_test_summary("fb_fft_get_optimal_size_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}