#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_adjacent_difference_basic");

    TEST_CASE("fb_prim_adjacent_difference computes pairwise differences");
    float input[4] = {2.0F, 5.0F, 9.0F, 8.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_adjacent_difference(4, input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_adjacent_difference status");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-6F, "fb_prim_adjacent_difference out[0]");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "fb_prim_adjacent_difference out[1]");
    ASSERT_EQ_FLT(output[2], 4.0F, 1e-6F, "fb_prim_adjacent_difference out[2]");
    ASSERT_EQ_FLT(output[3], -1.0F, 1e-6F, "fb_prim_adjacent_difference out[3]");

    TEST_CASE("fb_prim_adjacent_difference invalid n = 0 and NULL input return invalid");
    status = fb_prim_adjacent_difference(0, input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_adjacent_difference n = 0 invalid");
    status = fb_prim_adjacent_difference(4, NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_adjacent_difference NULL input invalid");

    print_test_summary("fb_prim_adjacent_difference_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
