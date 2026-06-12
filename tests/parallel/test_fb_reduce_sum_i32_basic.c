#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_sum_i32_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_sum_i32 basic");
    TEST_CASE("fb_reduce_sum_i32 rejects invalid arguments");

    const int32_t x[3] = {1, -2, 3};
    int64_t result = -1;

    ASSERT_EQ_INT((int)fb_reduce_sum_i32(3, NULL, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_sum_i32 rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_sum_i32(3, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_sum_i32 rejects null result");
}

static void test_fb_reduce_sum_i32_accumulates_and_quick_returns(void) {
    TEST_CASE("fb_reduce_sum_i32 accumulates and quick returns");

    const int32_t x[4] = {INT32_MAX, -7, -13, 5};
    int64_t result = 0;

    ASSERT_EQ_INT((int)fb_reduce_sum_i32(4, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_i32 status");
    ASSERT_EQ_INT((int)(result - (int64_t)INT32_MAX), -15, "fb_reduce_sum_i32 64-bit accumulation delta");

    result = 123;
    ASSERT_EQ_INT((int)fb_reduce_sum_i32(0, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_i32 n=0 status");
    ASSERT_EQ_INT((int)result, 0, "fb_reduce_sum_i32 n=0 returns zero");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_sum_i32_rejects_invalid_args();
    test_fb_reduce_sum_i32_accumulates_and_quick_returns();
    print_test_summary("fb_reduce_sum_i32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}