#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_reduce_warp_basic");

    TEST_CASE("fb_prim_reduce_warp matches the base reducer");
    float input[4] = {10.0F, -4.0F, -6.0F, 1.0F};
    float result = 0.0F;
    fb_status_t status = fb_prim_reduce_warp(4, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_warp status");
    ASSERT_EQ_FLT(result, 1.0F, 1e-6F, "fb_prim_reduce_warp mixed sum");

    float zeroes[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    result = -1.0F;
    status = fb_prim_reduce_warp(4, zeroes, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_warp zero status");
    ASSERT_EQ_FLT(result, 0.0F, 1e-6F, "fb_prim_reduce_warp zero sum");

    TEST_CASE("fb_prim_reduce_warp invalid n = 0 and NULL pointers return invalid");
    status = fb_prim_reduce_warp(0, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_warp n = 0 invalid");
    status = fb_prim_reduce_warp(4, NULL, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_warp NULL input invalid");
    status = fb_prim_reduce_warp(4, input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_warp NULL output invalid");

    print_test_summary("fb_prim_reduce_warp_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
