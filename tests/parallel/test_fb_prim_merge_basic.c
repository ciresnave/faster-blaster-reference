#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_merge_basic");

    TEST_CASE("fb_prim_merge combines two sorted ranges");
    float left[3] = {1.0F, 4.0F, 6.0F};
    float right[4] = {2.0F, 3.0F, 5.0F, 7.0F};
    float output[7] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_merge(left, 3, right, 4, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_merge status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "fb_prim_merge out[0]");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "fb_prim_merge out[1]");
    ASSERT_EQ_FLT(output[2], 3.0F, 1e-6F, "fb_prim_merge out[2]");
    ASSERT_EQ_FLT(output[3], 4.0F, 1e-6F, "fb_prim_merge out[3]");
    ASSERT_EQ_FLT(output[4], 5.0F, 1e-6F, "fb_prim_merge out[4]");
    ASSERT_EQ_FLT(output[5], 6.0F, 1e-6F, "fb_prim_merge out[5]");
    ASSERT_EQ_FLT(output[6], 7.0F, 1e-6F, "fb_prim_merge out[6]");

    TEST_CASE("fb_prim_merge handles an empty left range and NULL output is invalid");
    status = fb_prim_merge(left, 0, right, 4, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_merge empty left status");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-6F, "fb_prim_merge empty left out[0]");
    ASSERT_EQ_FLT(output[3], 7.0F, 1e-6F, "fb_prim_merge empty left out[3]");
    status = fb_prim_merge(left, 3, right, 4, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_merge NULL output invalid");

    print_test_summary("fb_prim_merge_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
