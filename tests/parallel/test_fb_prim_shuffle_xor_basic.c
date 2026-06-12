#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_shuffle_xor_basic");

    TEST_CASE("fb_prim_shuffle_xor swaps values by xor partner index");
    float input[4] = {10.0F, 20.0F, 30.0F, 40.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_shuffle_xor(4, input, output, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_shuffle_xor status");
    ASSERT_EQ_FLT(output[0], 20.0F, 1e-6F, "fb_prim_shuffle_xor out[0]");
    ASSERT_EQ_FLT(output[1], 10.0F, 1e-6F, "fb_prim_shuffle_xor out[1]");
    ASSERT_EQ_FLT(output[2], 40.0F, 1e-6F, "fb_prim_shuffle_xor out[2]");
    ASSERT_EQ_FLT(output[3], 30.0F, 1e-6F, "fb_prim_shuffle_xor out[3]");

    TEST_CASE("fb_prim_shuffle_xor invalid n = 0 and NULL input return invalid");
    status = fb_prim_shuffle_xor(0, input, output, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_shuffle_xor n = 0 invalid");
    status = fb_prim_shuffle_xor(4, NULL, output, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_shuffle_xor NULL input invalid");

    print_test_summary("fb_prim_shuffle_xor_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
