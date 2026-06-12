#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_fill_basic");

    TEST_CASE("fb_prim_fill writes the same value to every slot");
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_fill(4, output, -2.5F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_fill status");
    ASSERT_EQ_FLT(output[0], -2.5F, 1e-6F, "fb_prim_fill out[0]");
    ASSERT_EQ_FLT(output[1], -2.5F, 1e-6F, "fb_prim_fill out[1]");
    ASSERT_EQ_FLT(output[2], -2.5F, 1e-6F, "fb_prim_fill out[2]");
    ASSERT_EQ_FLT(output[3], -2.5F, 1e-6F, "fb_prim_fill out[3]");

    TEST_CASE("fb_prim_fill invalid n = 0 and NULL output return invalid");
    status = fb_prim_fill(0, output, 1.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_fill n = 0 invalid");
    status = fb_prim_fill(4, NULL, 1.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_fill NULL output invalid");

    print_test_summary("fb_prim_fill_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
