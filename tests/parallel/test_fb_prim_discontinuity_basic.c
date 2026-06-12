#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_discontinuity_basic");

    TEST_CASE("fb_prim_discontinuity marks the start of each run");
    float input[5] = {1.0F, 1.0F, 2.0F, 2.0F, 5.0F};
    int flags[5] = {0, 0, 0, 0, 0};
    fb_status_t status = fb_prim_discontinuity(5, input, flags);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_discontinuity status");
    ASSERT_EQ_INT(flags[0], 1, "fb_prim_discontinuity flag[0]");
    ASSERT_EQ_INT(flags[1], 0, "fb_prim_discontinuity flag[1]");
    ASSERT_EQ_INT(flags[2], 1, "fb_prim_discontinuity flag[2]");
    ASSERT_EQ_INT(flags[3], 0, "fb_prim_discontinuity flag[3]");
    ASSERT_EQ_INT(flags[4], 1, "fb_prim_discontinuity flag[4]");

    TEST_CASE("fb_prim_discontinuity invalid n = 0 and NULL flags return invalid");
    status = fb_prim_discontinuity(0, input, flags);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_discontinuity n = 0 invalid");
    status = fb_prim_discontinuity(5, input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_discontinuity NULL flags invalid");

    print_test_summary("fb_prim_discontinuity_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
