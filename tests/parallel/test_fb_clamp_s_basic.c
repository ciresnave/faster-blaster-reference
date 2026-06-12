#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_clamp_s_clamps_values_into_range(void) {
    TEST_SUITE("fb_clamp_s basic");
    TEST_CASE("fb_clamp_s clamps values into range");

    const float input[5] = {0.0f, 1.0f, 3.0f, 5.0f, 7.0f};
    float output[5] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_clamp_s(5, input, 2.0f, 4.0f, output), (int)FB_STATUS_SUCCESS, "fb_clamp_s status");
    ASSERT_EQ_FLT(output[0], 2.0f, 1e-5f, "clamp_s output[0]");
    ASSERT_EQ_FLT(output[1], 2.0f, 1e-5f, "clamp_s output[1]");
    ASSERT_EQ_FLT(output[2], 3.0f, 1e-5f, "clamp_s output[2]");
    ASSERT_EQ_FLT(output[3], 4.0f, 1e-5f, "clamp_s output[3]");
    ASSERT_EQ_FLT(output[4], 4.0f, 1e-5f, "clamp_s output[4]");
}

int main(void) {
    reset_test_stats();
    test_fb_clamp_s_clamps_values_into_range();
    print_test_summary("fb_clamp_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}