#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_argmin_s_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_argmin_s basic");
    TEST_CASE("fb_reduce_argmin_s rejects invalid arguments");

    const float x[3] = {1.0f, 2.0f, 3.0f};
    int idx = -1;

    ASSERT_EQ_INT((int)fb_reduce_argmin_s(0, x, &idx), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_argmin_s rejects n <= 0");
    ASSERT_EQ_INT((int)fb_reduce_argmin_s(3, NULL, &idx), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_argmin_s rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_argmin_s(3, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_argmin_s rejects null index output");
}

static void test_fb_reduce_argmin_s_returns_first_minimum_index(void) {
    TEST_CASE("fb_reduce_argmin_s returns first minimum index");

    const float x[5] = {5.0f, -7.5f, 4.0f, -7.5f, 3.0f};
    int idx = -1;

    ASSERT_EQ_INT((int)fb_reduce_argmin_s(5, x, &idx), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_argmin_s status");
    ASSERT_EQ_INT(idx, 1, "fb_reduce_argmin_s first minimum index");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_argmin_s_rejects_invalid_args();
    test_fb_reduce_argmin_s_returns_first_minimum_index();
    print_test_summary("fb_reduce_argmin_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}