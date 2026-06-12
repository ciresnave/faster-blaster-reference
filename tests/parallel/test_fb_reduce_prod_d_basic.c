#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_prod_d_multiplies_values(void) {
    TEST_CASE("fb_reduce_prod_d multiplies all elements");

    const double x[3] = {0.5, -3.0, 4.0};
    double result = 0.0;

    ASSERT_EQ_INT((int)fb_reduce_prod_d(3, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_prod_d status");
    ASSERT_EQ_DBL(result, -6.0, 1e-12, "fb_reduce_prod_d result");
}

static void test_fb_reduce_prod_d_zero_length_returns_multiplicative_identity(void) {
    TEST_CASE("fb_reduce_prod_d returns one for n=0");

    const double x[1] = {5.0};
    double result = 99.0;

    ASSERT_EQ_INT((int)fb_reduce_prod_d(0, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_prod_d zero-length status");
    ASSERT_EQ_DBL(result, 1.0, 1e-12, "fb_reduce_prod_d zero-length result");
}

int main(void) {
    TEST_SUITE("fb_reduce_prod_d basic");
    reset_test_stats();

    test_fb_reduce_prod_d_multiplies_values();
    test_fb_reduce_prod_d_zero_length_returns_multiplicative_identity();

    print_test_summary("fb_reduce_prod_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}