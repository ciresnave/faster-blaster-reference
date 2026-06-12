#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_merge_by_key_basic");

    TEST_CASE("fb_prim_merge_by_key merges sorted key value pairs");
    float keys1[2] = {1.0F, 4.0F};
    float vals1[2] = {10.0F, 40.0F};
    float keys2[3] = {2.0F, 3.0F, 5.0F};
    float vals2[3] = {20.0F, 30.0F, 50.0F};
    float keys_out[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float vals_out[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_merge_by_key(keys1, vals1, 2, keys2, vals2, 3, keys_out, vals_out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_merge_by_key status");
    ASSERT_EQ_FLT(keys_out[0], 1.0F, 1e-6F, "fb_prim_merge_by_key key[0]");
    ASSERT_EQ_FLT(keys_out[1], 2.0F, 1e-6F, "fb_prim_merge_by_key key[1]");
    ASSERT_EQ_FLT(keys_out[2], 3.0F, 1e-6F, "fb_prim_merge_by_key key[2]");
    ASSERT_EQ_FLT(keys_out[3], 4.0F, 1e-6F, "fb_prim_merge_by_key key[3]");
    ASSERT_EQ_FLT(keys_out[4], 5.0F, 1e-6F, "fb_prim_merge_by_key key[4]");
    ASSERT_EQ_FLT(vals_out[0], 10.0F, 1e-6F, "fb_prim_merge_by_key value[0]");
    ASSERT_EQ_FLT(vals_out[1], 20.0F, 1e-6F, "fb_prim_merge_by_key value[1]");
    ASSERT_EQ_FLT(vals_out[2], 30.0F, 1e-6F, "fb_prim_merge_by_key value[2]");
    ASSERT_EQ_FLT(vals_out[3], 40.0F, 1e-6F, "fb_prim_merge_by_key value[3]");
    ASSERT_EQ_FLT(vals_out[4], 50.0F, 1e-6F, "fb_prim_merge_by_key value[4]");

    TEST_CASE("fb_prim_merge_by_key handles an empty left range and NULL output is invalid");
    status = fb_prim_merge_by_key(keys1, vals1, 0, keys2, vals2, 3, keys_out, vals_out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_merge_by_key empty left status");
    ASSERT_EQ_FLT(keys_out[0], 2.0F, 1e-6F, "fb_prim_merge_by_key empty left key[0]");
    ASSERT_EQ_FLT(vals_out[2], 50.0F, 1e-6F, "fb_prim_merge_by_key empty left value[2]");
    status = fb_prim_merge_by_key(keys1, vals1, 2, keys2, vals2, 3, NULL, vals_out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_merge_by_key NULL keys_out invalid");

    print_test_summary("fb_prim_merge_by_key_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
