#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_gather_basic");

    TEST_CASE("fb_prim_gather reads elements by index order");
    float input[5] = {10.0F, 20.0F, 30.0F, 40.0F, 50.0F};
    int indices[3] = {4, 2, 0};
    float output[3] = {0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_gather(3, input, indices, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_gather status");
    ASSERT_EQ_FLT(output[0], 50.0F, 1e-6F, "fb_prim_gather out[0]");
    ASSERT_EQ_FLT(output[1], 30.0F, 1e-6F, "fb_prim_gather out[1]");
    ASSERT_EQ_FLT(output[2], 10.0F, 1e-6F, "fb_prim_gather out[2]");

    TEST_CASE("fb_prim_gather invalid n = 0 and NULL indices return invalid");
    status = fb_prim_gather(0, input, indices, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_gather n = 0 invalid");
    status = fb_prim_gather(3, input, NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_gather NULL indices invalid");

    print_test_summary("fb_prim_gather_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
