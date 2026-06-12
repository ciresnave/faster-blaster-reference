#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_min_d_finds_smallest_element(void) {
    TEST_CASE("fb_reduce_min_d returns the smallest element");

    const double x[4] = {2.5, -5.25, 1.0, 3.0};
    double result = 0.0;

    ASSERT_EQ_INT((int)fb_reduce_min_d(4, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_min_d status");
    ASSERT_EQ_DBL(result, -5.25, 1e-12, "fb_reduce_min_d result");
}

static void test_fb_reduce_min_d_rejects_non_positive_length(void) {
    TEST_CASE("fb_reduce_min_d rejects n<=0");

    const double x[1] = {1.0};
    double result = 0.0;

    ASSERT_EQ_INT((int)fb_reduce_min_d(0, x, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_min_d invalid length status");
}

int main(void) {
    TEST_SUITE("fb_reduce_min_d basic");
    reset_test_stats();

    test_fb_reduce_min_d_finds_smallest_element();
    test_fb_reduce_min_d_rejects_non_positive_length();

    print_test_summary("fb_reduce_min_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}