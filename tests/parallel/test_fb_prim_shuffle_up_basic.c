#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_shuffle_up_basic");

    TEST_CASE("fb_prim_shuffle_up shifts values toward higher indices");
    float input[5] = {10.0F, 20.0F, 30.0F, 40.0F, 50.0F};
    float output[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_shuffle_up(5, input, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_shuffle_up status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_prim_shuffle_up out[0]");
    ASSERT_EQ_FLT(output[1], 0.0F, 1e-6F, "fb_prim_shuffle_up out[1]");
    ASSERT_EQ_FLT(output[2], 10.0F, 1e-6F, "fb_prim_shuffle_up out[2]");
    ASSERT_EQ_FLT(output[3], 20.0F, 1e-6F, "fb_prim_shuffle_up out[3]");
    ASSERT_EQ_FLT(output[4], 30.0F, 1e-6F, "fb_prim_shuffle_up out[4]");

    TEST_CASE("fb_prim_shuffle_up invalid n = 0 and NULL output return invalid");
    status = fb_prim_shuffle_up(0, input, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_shuffle_up n = 0 invalid");
    status = fb_prim_shuffle_up(5, input, NULL, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_shuffle_up NULL output invalid");

    print_test_summary("fb_prim_shuffle_up_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
