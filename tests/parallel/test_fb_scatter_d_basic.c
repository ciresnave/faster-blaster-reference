#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_scatter_d_writes_last_value_for_duplicate_indices(void) {
    TEST_SUITE("fb_scatter_d basic");
    TEST_CASE("fb_scatter_d writes deterministically for duplicate indices");

    const double src[4] = {1.25, -3.5, 6.75, 8.0};
    const int idx[4] = {1, 3, 1, 0};
    double dst[5] = {-1.0, -1.0, -1.0, -1.0, -1.0};

    ASSERT_EQ_INT((int)fb_scatter_d(4, src, idx, dst, 5),
                  (int)FB_STATUS_SUCCESS,
                  "fb_scatter_d status");
    ASSERT_EQ_FLT((float)dst[0], 8.0f, 1e-5f, "scatter_d dst[0]");
    ASSERT_EQ_FLT((float)dst[1], 6.75f, 1e-5f, "scatter_d dst[1] last write wins");
    ASSERT_EQ_FLT((float)dst[2], -1.0f, 1e-5f, "scatter_d dst[2] untouched");
    ASSERT_EQ_FLT((float)dst[3], -3.5f, 1e-5f, "scatter_d dst[3]");
    ASSERT_EQ_FLT((float)dst[4], -1.0f, 1e-5f, "scatter_d dst[4] untouched");
}

static void test_fb_scatter_d_rejects_invalid_indices(void) {
    TEST_CASE("fb_scatter_d rejects negative and upper-bound indices");

    const double src[2] = {11.0, 12.0};
    const int negative_idx[2] = {-1, 1};
    const int upper_bound_idx[2] = {3, 1};
    double dst_negative[3] = {2.0, 4.0, 6.0};
    double dst_upper_bound[3] = {7.0, 9.0, 11.0};

    ASSERT_EQ_INT((int)fb_scatter_d(2, src, negative_idx, dst_negative, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_d rejects negative index");
    ASSERT_EQ_FLT((float)dst_negative[0], 2.0f, 1e-5f, "scatter_d negative dst[0] unchanged");
    ASSERT_EQ_FLT((float)dst_negative[1], 4.0f, 1e-5f, "scatter_d negative dst[1] unchanged");
    ASSERT_EQ_FLT((float)dst_negative[2], 6.0f, 1e-5f, "scatter_d negative dst[2] unchanged");

    ASSERT_EQ_INT((int)fb_scatter_d(2, src, upper_bound_idx, dst_upper_bound, 3),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_scatter_d rejects upper-bound index");
    ASSERT_EQ_FLT((float)dst_upper_bound[0], 7.0f, 1e-5f, "scatter_d upper-bound dst[0] unchanged");
    ASSERT_EQ_FLT((float)dst_upper_bound[1], 9.0f, 1e-5f, "scatter_d upper-bound dst[1] unchanged");
    ASSERT_EQ_FLT((float)dst_upper_bound[2], 11.0f, 1e-5f, "scatter_d upper-bound dst[2] unchanged");
}

int main(void) {
    reset_test_stats();
    test_fb_scatter_d_writes_last_value_for_duplicate_indices();
    test_fb_scatter_d_rejects_invalid_indices();
    print_test_summary("fb_scatter_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}