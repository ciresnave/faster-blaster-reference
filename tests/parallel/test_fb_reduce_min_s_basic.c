#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_min_s_finds_smallest_element(void) {
    TEST_CASE("fb_reduce_min_s returns the smallest element");

    const float x[4] = {2.0f, -5.0f, 1.5f, -1.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_reduce_min_s(4, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_min_s status");
    ASSERT_EQ_FLT(result, -5.0f, 1e-6f, "fb_reduce_min_s result");
}

static void test_fb_reduce_min_s_rejects_non_positive_length(void) {
    TEST_CASE("fb_reduce_min_s rejects n<=0");

    const float x[1] = {1.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_reduce_min_s(0, x, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_min_s invalid length status");
}

int main(void) {
    TEST_SUITE("fb_reduce_min_s basic");
    reset_test_stats();

    test_fb_reduce_min_s_finds_smallest_element();
    test_fb_reduce_min_s_rejects_non_positive_length();

    print_test_summary("fb_reduce_min_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}