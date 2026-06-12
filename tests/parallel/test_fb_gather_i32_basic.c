#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_gather_i32_collects_requested_integer_elements(void) {
    TEST_SUITE("fb_gather_i32 basic");
    TEST_CASE("fb_gather_i32 collects requested integer elements");

    const int32_t src[5] = {7, 11, 13, 17, 19};
    const int idx[4] = {1, 4, 0, 1};
    int32_t dst[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_gather_i32(4, src, idx, dst), (int)FB_STATUS_SUCCESS, "fb_gather_i32 status");
    ASSERT_EQ_INT((int)dst[0], 11, "gather_i32 dst[0]");
    ASSERT_EQ_INT((int)dst[1], 19, "gather_i32 dst[1]");
    ASSERT_EQ_INT((int)dst[2], 7, "gather_i32 dst[2]");
    ASSERT_EQ_INT((int)dst[3], 11, "gather_i32 dst[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_gather_i32_collects_requested_integer_elements();
    print_test_summary("fb_gather_i32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}