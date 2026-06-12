#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_shuffle_down_basic");

    TEST_CASE("fb_prim_shuffle_down shifts values toward lower indices");
    float input[5] = {10.0F, 20.0F, 30.0F, 40.0F, 50.0F};
    float output[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_shuffle_down(5, input, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_shuffle_down status");
    ASSERT_EQ_FLT(output[0], 30.0F, 1e-6F, "fb_prim_shuffle_down out[0]");
    ASSERT_EQ_FLT(output[1], 40.0F, 1e-6F, "fb_prim_shuffle_down out[1]");
    ASSERT_EQ_FLT(output[2], 50.0F, 1e-6F, "fb_prim_shuffle_down out[2]");
    ASSERT_EQ_FLT(output[3], 0.0F, 1e-6F, "fb_prim_shuffle_down out[3]");
    ASSERT_EQ_FLT(output[4], 0.0F, 1e-6F, "fb_prim_shuffle_down out[4]");

    TEST_CASE("fb_prim_shuffle_down invalid n = 0 and NULL output return invalid");
    status = fb_prim_shuffle_down(0, input, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_shuffle_down n = 0 invalid");
    status = fb_prim_shuffle_down(5, input, NULL, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_shuffle_down NULL output invalid");

    print_test_summary("fb_prim_shuffle_down_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
