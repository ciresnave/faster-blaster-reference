#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_gather_s_collects_requested_float_elements(void) {
    TEST_SUITE("fb_gather_s basic");
    TEST_CASE("fb_gather_s collects requested float elements");

    const float src[5] = {10.0f, 20.0f, 30.0f, 40.0f, 50.0f};
    const int idx[4] = {4, 2, 2, 0};
    float dst[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_gather_s(4, src, idx, dst), (int)FB_STATUS_SUCCESS, "fb_gather_s status");
    ASSERT_EQ_FLT(dst[0], 50.0f, 1e-5f, "gather_s dst[0]");
    ASSERT_EQ_FLT(dst[1], 30.0f, 1e-5f, "gather_s dst[1]");
    ASSERT_EQ_FLT(dst[2], 30.0f, 1e-5f, "gather_s dst[2]");
    ASSERT_EQ_FLT(dst[3], 10.0f, 1e-5f, "gather_s dst[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_gather_s_collects_requested_float_elements();
    print_test_summary("fb_gather_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}