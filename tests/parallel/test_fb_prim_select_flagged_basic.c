#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_select_flagged_basic");

    TEST_CASE("fb_prim_select_flagged copies only flagged elements");
    float input[5] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    int flags[5] = {0, 1, 0, 1, 1};
    float output[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = -1;
    fb_status_t status = fb_prim_select_flagged(5, input, flags, output, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_select_flagged status");
    ASSERT_EQ_INT(out_n, 3, "fb_prim_select_flagged count");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-6F, "fb_prim_select_flagged out[0]");
    ASSERT_EQ_FLT(output[1], 4.0F, 1e-6F, "fb_prim_select_flagged out[1]");
    ASSERT_EQ_FLT(output[2], 5.0F, 1e-6F, "fb_prim_select_flagged out[2]");

    TEST_CASE("fb_prim_select_flagged invalid n = 0 and NULL flags return invalid");
    status = fb_prim_select_flagged(0, input, flags, output, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_select_flagged n = 0 invalid");
    status = fb_prim_select_flagged(5, input, NULL, output, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_select_flagged NULL flags invalid");

    print_test_summary("fb_prim_select_flagged_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
