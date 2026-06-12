#include "fb_parallel.h"
#include "test_common.h"

static void test_fb_reduce_norminf_s_rejects_invalid_args(void) {
    TEST_SUITE("fb_reduce_norminf_s basic");
    TEST_CASE("fb_reduce_norminf_s rejects invalid arguments");

    const float x[2] = {-3.0f, 4.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_reduce_norminf_s(2, NULL, &result), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_norminf_s rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_norminf_s(2, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_norminf_s rejects null result");
}

static void test_fb_reduce_norminf_s_computes_max_abs_norm(void) {
    TEST_CASE("fb_reduce_norminf_s computes max absolute norm");

    const float x[2] = {-3.0f, 4.0f};
    float result = 0.0f;

    ASSERT_EQ_INT((int)fb_reduce_norminf_s(2, x, &result), (int)FB_STATUS_SUCCESS,
                  "fb_reduce_norminf_s status");
    ASSERT_EQ_FLT(result, 4.0f, 1e-6f, "fb_reduce_norminf_s norm");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_norminf_s_rejects_invalid_args();
    test_fb_reduce_norminf_s_computes_max_abs_norm();
    print_test_summary("fb_reduce_norminf_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}