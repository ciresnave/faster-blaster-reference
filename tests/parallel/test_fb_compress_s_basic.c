#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_compress_s_compacts_selected_values(void) {
    TEST_SUITE("fb_compress_s basic");
    TEST_CASE("fb_compress_s compacts selected values");

    const float input[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    const int mask[6] = {1, 0, 1, 0, 1, 1};
    float output[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    int out_n = 0;

    ASSERT_EQ_INT((int)fb_compress_s(6, input, mask, output, &out_n), (int)FB_STATUS_SUCCESS, "fb_compress_s status");
    ASSERT_EQ_INT(out_n, 4, "compress_s selected count");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-5f, "compress_s output[0]");
    ASSERT_EQ_FLT(output[1], 3.0f, 1e-5f, "compress_s output[1]");
    ASSERT_EQ_FLT(output[2], 5.0f, 1e-5f, "compress_s output[2]");
    ASSERT_EQ_FLT(output[3], 6.0f, 1e-5f, "compress_s output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_compress_s_compacts_selected_values();
    print_test_summary("fb_compress_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}