#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_is_size_optimal_detects_fast_sizes(void) {
    TEST_CASE("fb_fft_is_size_optimal recognizes fast sizes");

    ASSERT_EQ_INT(fb_fft_is_size_optimal(16), 1, "fb_fft_is_size_optimal(16)");
    ASSERT_EQ_INT(fb_fft_is_size_optimal(1), 1, "fb_fft_is_size_optimal(1)");
}

static void test_fb_fft_is_size_optimal_rejects_non_fast_sizes(void) {
    TEST_CASE("fb_fft_is_size_optimal rejects non-fast and nonpositive sizes");

    ASSERT_EQ_INT(fb_fft_is_size_optimal(13), 0, "fb_fft_is_size_optimal(13)");
    ASSERT_EQ_INT(fb_fft_is_size_optimal(0), 0, "fb_fft_is_size_optimal(0)");
    ASSERT_EQ_INT(fb_fft_is_size_optimal(-8), 0, "fb_fft_is_size_optimal(-8)");
}

int main(void) {
    TEST_SUITE("fb_fft_is_size_optimal_basic");
    test_fb_fft_is_size_optimal_detects_fast_sizes();
    test_fb_fft_is_size_optimal_rejects_non_fast_sizes();
    print_test_summary("fb_fft_is_size_optimal_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}