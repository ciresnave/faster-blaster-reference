#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_sum_s_accumulates_values(void) {
    TEST_CASE("fb_reduce_sum_s accumulates all elements");

    const float x[4] = {1.5f, -2.0f, 4.0f, 0.5f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_reduce_sum_s(4, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_s status");
    ASSERT_EQ_FLT(result, 4.0f, 1e-6f, "fb_reduce_sum_s result");
}

static void test_fb_reduce_sum_s_zero_length_returns_additive_identity(void) {
    TEST_CASE("fb_reduce_sum_s returns zero for n=0");

    const float x[1] = {7.0f};
    float result = 99.0f;

    ASSERT_EQ_INT((int)fb_reduce_sum_s(0, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_s zero-length status");
    ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "fb_reduce_sum_s zero-length result");
}

int main(void) {
    TEST_SUITE("fb_reduce_sum_s basic");
    reset_test_stats();

    test_fb_reduce_sum_s_accumulates_values();
    test_fb_reduce_sum_s_zero_length_returns_additive_identity();

    print_test_summary("fb_reduce_sum_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}