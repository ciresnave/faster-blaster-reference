#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_reduce_basic");

    TEST_CASE("fb_prim_reduce sums mixed float values");
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float result = -1.0F;
    fb_status_t status = fb_prim_reduce(4, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce status");
    ASSERT_EQ_FLT(result, 10.0F, 1e-6F, "fb_prim_reduce sum of 1..4");

    float canceling[3] = {-3.0F, 0.5F, 2.5F};
    result = 99.0F;
    status = fb_prim_reduce(3, canceling, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce canceling status");
    ASSERT_EQ_FLT(result, 0.0F, 1e-6F, "fb_prim_reduce canceling sum");

    TEST_CASE("fb_prim_reduce invalid n = 0 and NULL pointers return invalid");
    status = fb_prim_reduce(0, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce n = 0 invalid");
    status = fb_prim_reduce(4, NULL, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce NULL input invalid");
    status = fb_prim_reduce(4, input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce NULL output invalid");

    print_test_summary("fb_prim_reduce_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
