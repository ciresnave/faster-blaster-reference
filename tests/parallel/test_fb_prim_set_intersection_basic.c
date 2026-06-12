#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_set_intersection_basic");

    TEST_CASE("fb_prim_set_intersection keeps only common sorted values");
    float a[4] = {1.0F, 2.0F, 3.0F, 5.0F};
    float b[3] = {2.0F, 3.0F, 4.0F};
    float out[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = 0;
    fb_status_t status = fb_prim_set_intersection(a, 4, b, 3, out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_set_intersection status");
    ASSERT_EQ_INT(out_n, 2, "fb_prim_set_intersection out_n");
    ASSERT_EQ_FLT(out[0], 2.0F, 1e-6F, "fb_prim_set_intersection out[0]");
    ASSERT_EQ_FLT(out[1], 3.0F, 1e-6F, "fb_prim_set_intersection out[1]");

    TEST_CASE("fb_prim_set_intersection invalid negative length and NULL out_n return invalid");
    status = fb_prim_set_intersection(a, -1, b, 3, out, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_set_intersection negative length invalid");
    status = fb_prim_set_intersection(a, 4, b, 3, out, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_set_intersection NULL out_n invalid");

    print_test_summary("fb_prim_set_intersection_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
