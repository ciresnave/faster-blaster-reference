#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scatter_i32_writes_last_value_for_duplicate_indices(void) {
    TEST_SUITE("fb_scatter_i32 basic");
    TEST_CASE("fb_scatter_i32 writes deterministically for duplicate indices");

    const int32_t src[4] = {11, -3, 42, 99};
    const int idx[4] = {2, 1, 2, 4};
    int32_t dst[5] = {-7, -7, -7, -7, -7};

    ASSERT_EQ_INT((int)fb_scatter_i32(4, src, idx, dst, 5),
                  (int)FB_STATUS_SUCCESS,
                  "fb_scatter_i32 status");
    ASSERT_EQ_INT((int)dst[0], -7, "scatter_i32 dst[0] untouched");
    ASSERT_EQ_INT((int)dst[1], -3, "scatter_i32 dst[1]");
    ASSERT_EQ_INT((int)dst[2], 42, "scatter_i32 dst[2] last write wins");
    ASSERT_EQ_INT((int)dst[3], -7, "scatter_i32 dst[3] untouched");
    ASSERT_EQ_INT((int)dst[4], 99, "scatter_i32 dst[4]");
}

static void test_fb_scatter_i32_rejects_invalid_indices(void) {
    TEST_CASE("fb_scatter_i32 rejects negative and upper-bound indices");

    const int32_t src[2] = {5, 6};
    const int negative_idx[2] = {-1, 1};
    const int upper_bound_idx[2] = {3, 1};
    int32_t dst_negative[3] = {10, 20, 30};
    int32_t dst_upper_bound[3] = {40, 50, 60};

    ASSERT_EQ_INT((int)fb_scatter_i32(2, src, negative_idx, dst_negative, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_i32 rejects negative index");
    ASSERT_EQ_INT((int)dst_negative[0], 10, "scatter_i32 negative dst[0] unchanged");
    ASSERT_EQ_INT((int)dst_negative[1], 20, "scatter_i32 negative dst[1] unchanged");
    ASSERT_EQ_INT((int)dst_negative[2], 30, "scatter_i32 negative dst[2] unchanged");

    ASSERT_EQ_INT((int)fb_scatter_i32(2, src, upper_bound_idx, dst_upper_bound, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_i32 rejects upper-bound index");
    ASSERT_EQ_INT((int)dst_upper_bound[0], 40, "scatter_i32 upper-bound dst[0] unchanged");
    ASSERT_EQ_INT((int)dst_upper_bound[1], 50, "scatter_i32 upper-bound dst[1] unchanged");
    ASSERT_EQ_INT((int)dst_upper_bound[2], 60, "scatter_i32 upper-bound dst[2] unchanged");
}

int main(void) {
    reset_test_stats();
    test_fb_scatter_i32_writes_last_value_for_duplicate_indices();
    test_fb_scatter_i32_rejects_invalid_indices();
    print_test_summary("fb_scatter_i32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}