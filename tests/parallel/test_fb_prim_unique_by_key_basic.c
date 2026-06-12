#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_unique_by_key_basic");

    TEST_CASE("fb_prim_unique_by_key keeps the first value for each key run");
    float keys[5] = {1.0F, 1.0F, 2.0F, 2.0F, 4.0F};
    float values[5] = {10.0F, 11.0F, 20.0F, 21.0F, 40.0F};
    float keys_out[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float values_out[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = -1;
    fb_status_t status = fb_prim_unique_by_key(5, keys, values, keys_out, values_out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_unique_by_key status");
    ASSERT_EQ_INT(out_n, 3, "fb_prim_unique_by_key count");
    ASSERT_EQ_FLT(keys_out[0], 1.0F, 1e-6F, "fb_prim_unique_by_key key[0]");
    ASSERT_EQ_FLT(keys_out[1], 2.0F, 1e-6F, "fb_prim_unique_by_key key[1]");
    ASSERT_EQ_FLT(keys_out[2], 4.0F, 1e-6F, "fb_prim_unique_by_key key[2]");
    ASSERT_EQ_FLT(values_out[0], 10.0F, 1e-6F, "fb_prim_unique_by_key value[0]");
    ASSERT_EQ_FLT(values_out[1], 20.0F, 1e-6F, "fb_prim_unique_by_key value[1]");
    ASSERT_EQ_FLT(values_out[2], 40.0F, 1e-6F, "fb_prim_unique_by_key value[2]");

    TEST_CASE("fb_prim_unique_by_key invalid n = 0 and NULL outputs return invalid");
    status = fb_prim_unique_by_key(0, keys, values, keys_out, values_out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_unique_by_key n = 0 invalid");
    status = fb_prim_unique_by_key(5, keys, values, NULL, values_out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_unique_by_key NULL keys_out invalid");

    print_test_summary("fb_prim_unique_by_key_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
