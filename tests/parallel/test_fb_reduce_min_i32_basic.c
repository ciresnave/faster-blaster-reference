#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_min_i32_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_min_i32 basic");
    TEST_CASE("fb_reduce_min_i32 rejects invalid arguments");

    const int32_t x[3] = {4, -7, 9};
    int32_t result = 0;

    ASSERT_EQ_INT((int)fb_reduce_min_i32(0, x, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_min_i32 rejects n <= 0");
    ASSERT_EQ_INT((int)fb_reduce_min_i32(3, NULL, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_min_i32 rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_min_i32(3, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_min_i32 rejects null result");
}

static void test_fb_reduce_min_i32_returns_smallest_value(void) {
    TEST_CASE("fb_reduce_min_i32 returns smallest value");

    const int32_t x[5] = {4, -7, 9, INT32_MIN + 5, -7};
    int32_t result = 0;

    ASSERT_EQ_INT((int)fb_reduce_min_i32(5, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_min_i32 status");
    ASSERT_EQ_INT(result, INT32_MIN + 5, "fb_reduce_min_i32 minimum value");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_min_i32_rejects_invalid_args();
    test_fb_reduce_min_i32_returns_smallest_value();
    print_test_summary("fb_reduce_min_i32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}