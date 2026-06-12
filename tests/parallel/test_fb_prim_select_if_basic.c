#include "fb_prim.h"
#include "test_common.h"

static int is_large(float x) {
    return x >= 2.0F;
}

int main(void) {
    TEST_SUITE("fb_prim_select_if_basic");

    TEST_CASE("fb_prim_select_if copies only values that satisfy the predicate");
    float input[5] = {-1.0F, 2.0F, 0.0F, 5.0F, 3.5F};
    float output[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = -1;
    fb_status_t status = fb_prim_select_if(5, input, output, &out_n, is_large);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_select_if status");
    ASSERT_EQ_INT(out_n, 3, "fb_prim_select_if count");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-6F, "fb_prim_select_if out[0]");
    ASSERT_EQ_FLT(output[1], 5.0F, 1e-6F, "fb_prim_select_if out[1]");
    ASSERT_EQ_FLT(output[2], 3.5F, 1e-6F, "fb_prim_select_if out[2]");

    TEST_CASE("fb_prim_select_if invalid n = 0 and NULL predicate return invalid");
    status = fb_prim_select_if(0, input, output, &out_n, is_large);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_select_if n = 0 invalid");
    status = fb_prim_select_if(5, input, output, &out_n, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_select_if NULL predicate invalid");

    print_test_summary("fb_prim_select_if_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
