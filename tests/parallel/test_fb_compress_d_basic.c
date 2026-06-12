#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_compress_d_compacts_selected_values(void) {
    TEST_SUITE("fb_compress_d basic");
    TEST_CASE("fb_compress_d compacts selected values");

    const double input[5] = {1.5, 2.5, 3.5, 4.5, 5.5};
    const int mask[5] = {0, 1, 1, 0, 1};
    double output[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    int out_n = 0;

    ASSERT_EQ_INT((int)fb_compress_d(5, input, mask, output, &out_n), (int)FB_STATUS_SUCCESS, "fb_compress_d status");
    ASSERT_EQ_INT(out_n, 3, "compress_d selected count");
    ASSERT_EQ_FLT((float)output[0], 2.5f, 1e-5f, "compress_d output[0]");
    ASSERT_EQ_FLT((float)output[1], 3.5f, 1e-5f, "compress_d output[1]");
    ASSERT_EQ_FLT((float)output[2], 5.5f, 1e-5f, "compress_d output[2]");
}

int main(void) {
    reset_test_stats();
    test_fb_compress_d_compacts_selected_values();
    print_test_summary("fb_compress_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}