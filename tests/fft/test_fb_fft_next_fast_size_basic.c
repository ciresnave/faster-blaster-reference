#include "fb_fft.h"
#include "test_common.h"

static void test_fb_fft_next_fast_size_handles_small_and_nonpositive_inputs(void) {
    TEST_CASE("fb_fft_next_fast_size handles nonpositive and unit inputs");

    ASSERT_EQ_INT(fb_fft_next_fast_size(-5), 1, "fb_fft_next_fast_size(-5)");
    ASSERT_EQ_INT(fb_fft_next_fast_size(0), 1, "fb_fft_next_fast_size(0)");
    ASSERT_EQ_INT(fb_fft_next_fast_size(1), 1, "fb_fft_next_fast_size(1)");
}

static void test_fb_fft_next_fast_size_rounds_up_to_power_of_two(void) {
    TEST_CASE("fb_fft_next_fast_size rounds up to the next power of two");

    ASSERT_EQ_INT(fb_fft_next_fast_size(7), 8, "fb_fft_next_fast_size(7)");
    ASSERT_EQ_INT(fb_fft_next_fast_size(8), 8, "fb_fft_next_fast_size(8)");
    ASSERT_EQ_INT(fb_fft_next_fast_size(9), 16, "fb_fft_next_fast_size(9)");
    ASSERT_EQ_INT(fb_fft_next_fast_size(100), 128, "fb_fft_next_fast_size(100)");
}

int main(void) {
    TEST_SUITE("fb_fft_next_fast_size_basic");
    test_fb_fft_next_fast_size_handles_small_and_nonpositive_inputs();
    test_fb_fft_next_fast_size_rounds_up_to_power_of_two();
    print_test_summary("fb_fft_next_fast_size_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}