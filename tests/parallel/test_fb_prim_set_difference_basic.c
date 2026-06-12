#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_set_difference_basic");

    TEST_CASE("fb_prim_set_difference keeps values present only in the left input");
    float a[4] = {1.0F, 2.0F, 3.0F, 5.0F};
    float b[2] = {2.0F, 4.0F};
    float out[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = 0;
    fb_status_t status = fb_prim_set_difference(a, 4, b, 2, out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_set_difference status");
    ASSERT_EQ_INT(out_n, 3, "fb_prim_set_difference out_n");
    ASSERT_EQ_FLT(out[0], 1.0F, 1e-6F, "fb_prim_set_difference out[0]");
    ASSERT_EQ_FLT(out[1], 3.0F, 1e-6F, "fb_prim_set_difference out[1]");
    ASSERT_EQ_FLT(out[2], 5.0F, 1e-6F, "fb_prim_set_difference out[2]");

    TEST_CASE("fb_prim_set_difference invalid negative length and NULL output return invalid");
    status = fb_prim_set_difference(a, -1, b, 2, out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_set_difference negative length invalid");
    status = fb_prim_set_difference(a, 4, b, 2, NULL, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_set_difference NULL output invalid");

    print_test_summary("fb_prim_set_difference_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
