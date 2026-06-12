#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_sort_keys_basic");

    TEST_CASE("fb_prim_sort_keys sorts float keys in ascending order");
    float keys[5] = {4.0F, 1.0F, 3.0F, 2.0F, -1.0F};
    fb_status_t status = fb_prim_sort_keys(5, keys);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_sort_keys status");
    ASSERT_EQ_FLT(keys[0], -1.0F, 1e-6F, "fb_prim_sort_keys key[0]");
    ASSERT_EQ_FLT(keys[1], 1.0F, 1e-6F, "fb_prim_sort_keys key[1]");
    ASSERT_EQ_FLT(keys[2], 2.0F, 1e-6F, "fb_prim_sort_keys key[2]");
    ASSERT_EQ_FLT(keys[3], 3.0F, 1e-6F, "fb_prim_sort_keys key[3]");
    ASSERT_EQ_FLT(keys[4], 4.0F, 1e-6F, "fb_prim_sort_keys key[4]");

    TEST_CASE("fb_prim_sort_keys invalid n = 0 and NULL keys return invalid");
    status = fb_prim_sort_keys(0, keys);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_sort_keys n = 0 invalid");
    status = fb_prim_sort_keys(5, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_sort_keys NULL keys invalid");

    print_test_summary("fb_prim_sort_keys_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
