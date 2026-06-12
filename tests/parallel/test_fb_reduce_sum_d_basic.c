#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_sum_d_accumulates_values(void) {
    TEST_CASE("fb_reduce_sum_d accumulates all elements");

    const double x[4] = {1.25, -2.5, 4.0, 0.75};
    double result = 0.0;

    ASSERT_EQ_INT((int)fb_reduce_sum_d(4, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_d status");
    ASSERT_EQ_DBL(result, 3.5, 1e-12, "fb_reduce_sum_d result");
}

static void test_fb_reduce_sum_d_zero_length_returns_additive_identity(void) {
    TEST_CASE("fb_reduce_sum_d returns zero for n=0");

    const double x[1] = {9.0};
    double result = 99.0;

    ASSERT_EQ_INT((int)fb_reduce_sum_d(0, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_d zero-length status");
    ASSERT_EQ_DBL(result, 0.0, 1e-12, "fb_reduce_sum_d zero-length result");
}

int main(void) {
    TEST_SUITE("fb_reduce_sum_d basic");
    reset_test_stats();

    test_fb_reduce_sum_d_accumulates_values();
    test_fb_reduce_sum_d_zero_length_returns_additive_identity();

    print_test_summary("fb_reduce_sum_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}