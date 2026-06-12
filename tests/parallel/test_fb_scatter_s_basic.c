#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scatter_s_writes_last_value_for_duplicate_indices(void) {
    TEST_SUITE("fb_scatter_s basic");
    TEST_CASE("fb_scatter_s writes deterministically for duplicate indices");

    const float src[4] = {1.5f, -2.0f, 7.25f, 9.0f};
    const int idx[4] = {2, 0, 2, 3};
    float dst[5] = {-1.0f, -1.0f, -1.0f, -1.0f, -1.0f};

    ASSERT_EQ_INT((int)fb_scatter_s(4, src, idx, dst, 5),
                  (int)FB_STATUS_SUCCESS,
                  "fb_scatter_s status");
    ASSERT_EQ_FLT(dst[0], -2.0f, 1e-5f, "scatter_s dst[0]");
    ASSERT_EQ_FLT(dst[1], -1.0f, 1e-5f, "scatter_s dst[1] untouched");
    ASSERT_EQ_FLT(dst[2], 7.25f, 1e-5f, "scatter_s dst[2] last write wins");
    ASSERT_EQ_FLT(dst[3], 9.0f, 1e-5f, "scatter_s dst[3]");
    ASSERT_EQ_FLT(dst[4], -1.0f, 1e-5f, "scatter_s dst[4] untouched");
}

static void test_fb_scatter_s_rejects_invalid_indices(void) {
    TEST_CASE("fb_scatter_s rejects negative and upper-bound indices");

    const float src[2] = {5.0f, 6.0f};
    const int negative_idx[2] = {-1, 1};
    const int upper_bound_idx[2] = {3, 1};
    float dst_negative[3] = {10.0f, 20.0f, 30.0f};
    float dst_upper_bound[3] = {40.0f, 50.0f, 60.0f};

    ASSERT_EQ_INT((int)fb_scatter_s(2, src, negative_idx, dst_negative, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_s rejects negative index");
    ASSERT_EQ_FLT(dst_negative[0], 10.0f, 1e-5f, "scatter_s negative dst[0] unchanged");
    ASSERT_EQ_FLT(dst_negative[1], 20.0f, 1e-5f, "scatter_s negative dst[1] unchanged");
    ASSERT_EQ_FLT(dst_negative[2], 30.0f, 1e-5f, "scatter_s negative dst[2] unchanged");

    ASSERT_EQ_INT((int)fb_scatter_s(2, src, upper_bound_idx, dst_upper_bound, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_s rejects upper-bound index");
    ASSERT_EQ_FLT(dst_upper_bound[0], 40.0f, 1e-5f, "scatter_s upper-bound dst[0] unchanged");
    ASSERT_EQ_FLT(dst_upper_bound[1], 50.0f, 1e-5f, "scatter_s upper-bound dst[1] unchanged");
    ASSERT_EQ_FLT(dst_upper_bound[2], 60.0f, 1e-5f, "scatter_s upper-bound dst[2] unchanged");
}

int main(void) {
    reset_test_stats();
    test_fb_scatter_s_writes_last_value_for_duplicate_indices();
    test_fb_scatter_s_rejects_invalid_indices();
    print_test_summary("fb_scatter_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}