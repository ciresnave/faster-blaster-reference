#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_clamp_d_clamps_values_into_range(void) {
    TEST_SUITE("fb_clamp_d basic");
    TEST_CASE("fb_clamp_d clamps values into range");

    const double input[5] = {-1.0, 0.5, 2.5, 4.5, 9.0};
    double output[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_clamp_d(5, input, 1.0, 4.0, output), (int)FB_STATUS_SUCCESS, "fb_clamp_d status");
    ASSERT_EQ_FLT((float)output[0], 1.0f, 1e-5f, "clamp_d output[0]");
    ASSERT_EQ_FLT((float)output[1], 1.0f, 1e-5f, "clamp_d output[1]");
    ASSERT_EQ_FLT((float)output[2], 2.5f, 1e-5f, "clamp_d output[2]");
    ASSERT_EQ_FLT((float)output[3], 4.0f, 1e-5f, "clamp_d output[3]");
    ASSERT_EQ_FLT((float)output[4], 4.0f, 1e-5f, "clamp_d output[4]");
}

int main(void) {
    reset_test_stats();
    test_fb_clamp_d_clamps_values_into_range();
    print_test_summary("fb_clamp_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}