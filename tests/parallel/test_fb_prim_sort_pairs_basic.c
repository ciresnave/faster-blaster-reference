#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_sort_pairs_basic");

    TEST_CASE("fb_prim_sort_pairs reorders values with their keys");
    float keys[4] = {3.0F, 1.0F, 4.0F, 2.0F};
    float values[4] = {30.0F, 10.0F, 40.0F, 20.0F};
    fb_status_t status = fb_prim_sort_pairs(4, keys, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_sort_pairs status");
    ASSERT_EQ_FLT(keys[0], 1.0F, 1e-6F, "fb_prim_sort_pairs key[0]");
    ASSERT_EQ_FLT(keys[1], 2.0F, 1e-6F, "fb_prim_sort_pairs key[1]");
    ASSERT_EQ_FLT(keys[2], 3.0F, 1e-6F, "fb_prim_sort_pairs key[2]");
    ASSERT_EQ_FLT(keys[3], 4.0F, 1e-6F, "fb_prim_sort_pairs key[3]");
    ASSERT_EQ_FLT(values[0], 10.0F, 1e-6F, "fb_prim_sort_pairs value[0]");
    ASSERT_EQ_FLT(values[1], 20.0F, 1e-6F, "fb_prim_sort_pairs value[1]");
    ASSERT_EQ_FLT(values[2], 30.0F, 1e-6F, "fb_prim_sort_pairs value[2]");
    ASSERT_EQ_FLT(values[3], 40.0F, 1e-6F, "fb_prim_sort_pairs value[3]");

    TEST_CASE("fb_prim_sort_pairs invalid NULL values and n = 0 return invalid");
    status = fb_prim_sort_pairs(0, keys, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_sort_pairs n = 0 invalid");
    status = fb_prim_sort_pairs(4, keys, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_sort_pairs NULL values invalid");

    print_test_summary("fb_prim_sort_pairs_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
