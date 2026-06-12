#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_merge_sort_basic");

    TEST_CASE("fb_prim_merge_sort sorts the full input array");
    float input[5] = {5.0F, 1.0F, 4.0F, 2.0F, 3.0F};
    fb_status_t status = fb_prim_merge_sort(5, input);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_merge_sort status");
    ASSERT_EQ_FLT(input[0], 1.0F, 1e-6F, "fb_prim_merge_sort out[0]");
    ASSERT_EQ_FLT(input[1], 2.0F, 1e-6F, "fb_prim_merge_sort out[1]");
    ASSERT_EQ_FLT(input[2], 3.0F, 1e-6F, "fb_prim_merge_sort out[2]");
    ASSERT_EQ_FLT(input[3], 4.0F, 1e-6F, "fb_prim_merge_sort out[3]");
    ASSERT_EQ_FLT(input[4], 5.0F, 1e-6F, "fb_prim_merge_sort out[4]");

    TEST_CASE("fb_prim_merge_sort invalid n = 0 and NULL input return invalid");
    status = fb_prim_merge_sort(0, input);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_merge_sort n = 0 invalid");
    status = fb_prim_merge_sort(5, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_merge_sort NULL input invalid");

    print_test_summary("fb_prim_merge_sort_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
