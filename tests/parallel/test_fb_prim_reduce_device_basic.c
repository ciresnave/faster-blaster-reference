#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_reduce_device_basic");

    TEST_CASE("fb_prim_reduce_device matches the base reducer");
    float input[4] = {8.0F, -1.5F, -2.5F, 1.0F};
    float result = 0.0F;
    fb_status_t status = fb_prim_reduce_device(4, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_device status");
    ASSERT_EQ_FLT(result, 5.0F, 1e-6F, "fb_prim_reduce_device mixed sum");

    float small[4] = {0.125F, 0.125F, 0.25F, 0.5F};
    result = -1.0F;
    status = fb_prim_reduce_device(4, small, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_device fractional status");
    ASSERT_EQ_FLT(result, 1.0F, 1e-6F, "fb_prim_reduce_device fractional sum");

    TEST_CASE("fb_prim_reduce_device invalid n = 0 and NULL pointers return invalid");
    status = fb_prim_reduce_device(0, input, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_device n = 0 invalid");
    status = fb_prim_reduce_device(4, NULL, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_device NULL input invalid");
    status = fb_prim_reduce_device(4, input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_device NULL output invalid");

    print_test_summary("fb_prim_reduce_device_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
