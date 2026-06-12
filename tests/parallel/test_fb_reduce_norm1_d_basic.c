#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_norm1_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_norm1_d basic");
    TEST_CASE("fb_reduce_norm1_d rejects invalid arguments");

    const double x[2] = {-3.0, 4.0};
    double result = 0.0;

    ASSERT_EQ_INT((int)fb_reduce_norm1_d(2, NULL, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_norm1_d rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_norm1_d(2, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_norm1_d rejects null result");
}

static void test_fb_reduce_norm1_d_computes_l1_norm(void) {
    TEST_CASE("fb_reduce_norm1_d computes L1 norm");

    const double x[2] = {-3.0, 4.0};
    double result = 0.0;

    ASSERT_EQ_INT((int)fb_reduce_norm1_d(2, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_norm1_d status");
    ASSERT_EQ_DBL(result, 7.0, 1e-12, "fb_reduce_norm1_d norm");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_norm1_d_rejects_invalid_args();
    test_fb_reduce_norm1_d_computes_l1_norm();
    print_test_summary("fb_reduce_norm1_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}