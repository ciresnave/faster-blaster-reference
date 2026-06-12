#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_axis_max_s_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_axis_max_s basic");
    TEST_CASE("fb_reduce_axis_max_s rejects invalid arguments");

    const float A[6] = {1.0f, 5.0f, 3.0f, 4.0f, 2.0f, 6.0f};
    float out[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_reduce_axis_max_s(2, 3, NULL, 0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_axis_max_s rejects null matrix");
    ASSERT_EQ_INT((int)fb_reduce_axis_max_s(2, 3, A, 0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_axis_max_s rejects null output");
    ASSERT_EQ_INT((int)fb_reduce_axis_max_s(2, 3, A, -1, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_axis_max_s rejects invalid axis");
}

static void test_fb_reduce_axis_max_s_reduces_rows_and_columns(void) {
    TEST_CASE("fb_reduce_axis_max_s reduces rows and columns");

    const float A[6] = {1.0f, 5.0f, 3.0f, 4.0f, 2.0f, 6.0f};
    float out_cols[3] = {0.0f, 0.0f, 0.0f};
    float out_rows[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_reduce_axis_max_s(2, 3, A, 0, out_cols), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_axis_max_s axis 0 status");
    ASSERT_EQ_FLT(out_cols[0], 4.0f, 1e-5f, "fb_reduce_axis_max_s axis 0 col 0");
    ASSERT_EQ_FLT(out_cols[1], 5.0f, 1e-5f, "fb_reduce_axis_max_s axis 0 col 1");
    ASSERT_EQ_FLT(out_cols[2], 6.0f, 1e-5f, "fb_reduce_axis_max_s axis 0 col 2");

    ASSERT_EQ_INT((int)fb_reduce_axis_max_s(2, 3, A, 1, out_rows), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_axis_max_s axis 1 status");
    ASSERT_EQ_FLT(out_rows[0], 5.0f, 1e-5f, "fb_reduce_axis_max_s axis 1 row 0");
    ASSERT_EQ_FLT(out_rows[1], 6.0f, 1e-5f, "fb_reduce_axis_max_s axis 1 row 1");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_axis_max_s_rejects_invalid_args();
    test_fb_reduce_axis_max_s_reduces_rows_and_columns();
    print_test_summary("fb_reduce_axis_max_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}