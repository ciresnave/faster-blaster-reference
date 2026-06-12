#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_set_union_basic");

    TEST_CASE("fb_prim_set_union merges sorted inputs without duplicate repeats");
    float a[3] = {1.0F, 3.0F, 5.0F};
    float b[3] = {2.0F, 3.0F, 4.0F};
    float out[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = 0;
    fb_status_t status = fb_prim_set_union(a, 3, b, 3, out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_set_union status");
    ASSERT_EQ_INT(out_n, 5, "fb_prim_set_union out_n");
    ASSERT_EQ_FLT(out[0], 1.0F, 1e-6F, "fb_prim_set_union out[0]");
    ASSERT_EQ_FLT(out[1], 2.0F, 1e-6F, "fb_prim_set_union out[1]");
    ASSERT_EQ_FLT(out[2], 3.0F, 1e-6F, "fb_prim_set_union out[2]");
    ASSERT_EQ_FLT(out[3], 4.0F, 1e-6F, "fb_prim_set_union out[3]");
    ASSERT_EQ_FLT(out[4], 5.0F, 1e-6F, "fb_prim_set_union out[4]");

    TEST_CASE("fb_prim_set_union invalid negative length and NULL output return invalid");
    status = fb_prim_set_union(a, -1, b, 3, out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_set_union negative length invalid");
    status = fb_prim_set_union(a, 3, b, 3, NULL, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_set_union NULL output invalid");

    print_test_summary("fb_prim_set_union_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
