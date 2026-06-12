#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_reduce_block_basic");

    TEST_CASE("fb_prim_reduce_block matches the base reducer");
    float input[4] = {5.0F, -2.0F, 1.0F, -4.0F};
    float result = 0.0F;
    fb_status_t status = fb_prim_reduce_block(4, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_block status");
    ASSERT_EQ_FLT(result, 0.0F, 1e-6F, "fb_prim_reduce_block zero sum");

    float positives[3] = {0.25F, 0.5F, 0.75F};
    result = -1.0F;
    status = fb_prim_reduce_block(3, positives, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_block positive status");
    ASSERT_EQ_FLT(result, 1.5F, 1e-6F, "fb_prim_reduce_block positive sum");

    TEST_CASE("fb_prim_reduce_block invalid n = 0 and NULL pointers return invalid");
    status = fb_prim_reduce_block(0, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_block n = 0 invalid");
    status = fb_prim_reduce_block(4, NULL, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_block NULL input invalid");
    status = fb_prim_reduce_block(4, input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_block NULL output invalid");

    print_test_summary("fb_prim_reduce_block_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
