#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_sum_u32_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_sum_u32 basic");
    TEST_CASE("fb_reduce_sum_u32 rejects invalid arguments");

    const uint32_t x[3] = {1U, 2U, 3U};
    uint64_t result = 0;

    ASSERT_EQ_INT((int)fb_reduce_sum_u32(3, NULL, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_sum_u32 rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_sum_u32(3, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_sum_u32 rejects null result");
}

static void test_fb_reduce_sum_u32_accumulates_and_quick_returns(void) {
    TEST_CASE("fb_reduce_sum_u32 accumulates and quick returns");

    const uint32_t x[3] = {UINT32_MAX, 2U, 3U};
    uint64_t result = 0;

    ASSERT_EQ_INT((int)fb_reduce_sum_u32(3, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_u32 status");
    ASSERT_TRUE(result == (uint64_t)UINT32_MAX + 5U, "fb_reduce_sum_u32 64-bit accumulation");

    result = 123U;
    ASSERT_EQ_INT((int)fb_reduce_sum_u32(0, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_sum_u32 n=0 status");
    ASSERT_TRUE(result == 0U, "fb_reduce_sum_u32 n=0 returns zero");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_sum_u32_rejects_invalid_args();
    test_fb_reduce_sum_u32_accumulates_and_quick_returns();
    print_test_summary("fb_reduce_sum_u32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}