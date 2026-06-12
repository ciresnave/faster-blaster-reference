#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_axis_sum_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_axis_sum_d basic");
    TEST_CASE("fb_reduce_axis_sum_d rejects invalid arguments");

    const double A[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double out[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_reduce_axis_sum_d(2, 3, NULL, 0, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_axis_sum_d rejects null matrix");
    ASSERT_EQ_INT((int)fb_reduce_axis_sum_d(2, 3, A, 0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_axis_sum_d rejects null output");
    ASSERT_EQ_INT((int)fb_reduce_axis_sum_d(2, 3, A, 2, out), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_axis_sum_d rejects invalid axis");
}

static void test_fb_reduce_axis_sum_d_reduces_rows_and_columns(void) {
    TEST_CASE("fb_reduce_axis_sum_d reduces rows and columns");

    const double A[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double out_cols[3] = {0.0, 0.0, 0.0};
    double out_rows[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_reduce_axis_sum_d(2, 3, A, 0, out_cols), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_axis_sum_d axis 0 status");
    ASSERT_EQ_DBL(out_cols[0], 5.0, 1e-12, "fb_reduce_axis_sum_d axis 0 col 0");
    ASSERT_EQ_DBL(out_cols[1], 7.0, 1e-12, "fb_reduce_axis_sum_d axis 0 col 1");
    ASSERT_EQ_DBL(out_cols[2], 9.0, 1e-12, "fb_reduce_axis_sum_d axis 0 col 2");

    ASSERT_EQ_INT((int)fb_reduce_axis_sum_d(2, 3, A, 1, out_rows), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_axis_sum_d axis 1 status");
    ASSERT_EQ_DBL(out_rows[0], 6.0, 1e-12, "fb_reduce_axis_sum_d axis 1 row 0");
    ASSERT_EQ_DBL(out_rows[1], 15.0, 1e-12, "fb_reduce_axis_sum_d axis 1 row 1");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_axis_sum_d_rejects_invalid_args();
    test_fb_reduce_axis_sum_d_reduces_rows_and_columns();
    print_test_summary("fb_reduce_axis_sum_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}