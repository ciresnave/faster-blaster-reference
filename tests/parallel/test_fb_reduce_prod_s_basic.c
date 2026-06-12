#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_prod_s_multiplies_values(void) {
    TEST_CASE("fb_reduce_prod_s multiplies all elements");

    const float x[3] = {1.5f, -2.0f, 4.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_reduce_prod_s(3, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_prod_s status");
    ASSERT_EQ_FLT(result, -12.0f, 1e-6f, "fb_reduce_prod_s result");
}

static void test_fb_reduce_prod_s_zero_length_returns_multiplicative_identity(void) {
    TEST_CASE("fb_reduce_prod_s returns one for n=0");

    const float x[1] = {5.0f};
    float result = 99.0f;

    ASSERT_EQ_INT((int)fb_reduce_prod_s(0, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_prod_s zero-length status");
    ASSERT_EQ_FLT(result, 1.0f, 1e-6f, "fb_reduce_prod_s zero-length result");
}

int main(void) {
    TEST_SUITE("fb_reduce_prod_s basic");
    reset_test_stats();

    test_fb_reduce_prod_s_multiplies_values();
    test_fb_reduce_prod_s_zero_length_returns_multiplicative_identity();

    print_test_summary("fb_reduce_prod_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}