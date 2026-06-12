#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_argmin_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_argmin_d basic");
    TEST_CASE("fb_reduce_argmin_d rejects invalid arguments");

    const double x[3] = {1.0, 2.0, 3.0};
    int idx = -1;

    ASSERT_EQ_INT((int)fb_reduce_argmin_d(0, x, &idx), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_argmin_d rejects n <= 0");
    ASSERT_EQ_INT((int)fb_reduce_argmin_d(3, NULL, &idx), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_argmin_d rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_argmin_d(3, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_argmin_d rejects null index output");
}

static void test_fb_reduce_argmin_d_returns_first_minimum_index(void) {
    TEST_CASE("fb_reduce_argmin_d returns first minimum index");

    const double x[5] = {5.0, -7.5, 4.0, -7.5, 3.0};
    int idx = -1;

    ASSERT_EQ_INT((int)fb_reduce_argmin_d(5, x, &idx), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_argmin_d status");
    ASSERT_EQ_INT(idx, 1, "fb_reduce_argmin_d first minimum index");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_argmin_d_rejects_invalid_args();
    test_fb_reduce_argmin_d_returns_first_minimum_index();
    print_test_summary("fb_reduce_argmin_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}