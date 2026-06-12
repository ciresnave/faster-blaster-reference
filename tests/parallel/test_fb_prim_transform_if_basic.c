#include "fb_prim.h"
#include "test_common.h"

static float double_value(float x) {
    return 2.0F * x;
}

static int is_positive(float x) {
    return x > 0.0F;
}

int main(void) {
    TEST_SUITE("fb_prim_transform_if_basic");

    TEST_CASE("fb_prim_transform_if only transforms values that satisfy the predicate");
    float input[4] = {-2.0F, -1.0F, 0.0F, 3.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_transform_if(4, input, output, double_value, is_positive);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_transform_if status");
    ASSERT_EQ_FLT(output[0], -2.0F, 1e-6F, "fb_prim_transform_if out[0]");
    ASSERT_EQ_FLT(output[1], -1.0F, 1e-6F, "fb_prim_transform_if out[1]");
    ASSERT_EQ_FLT(output[2], 0.0F, 1e-6F, "fb_prim_transform_if out[2]");
    ASSERT_EQ_FLT(output[3], 6.0F, 1e-6F, "fb_prim_transform_if out[3]");

    TEST_CASE("fb_prim_transform_if invalid n = 0 and NULL predicate return invalid");
    status = fb_prim_transform_if(0, input, output, double_value, is_positive);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_transform_if n = 0 invalid");
    status = fb_prim_transform_if(4, input, output, double_value, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_transform_if NULL predicate invalid");

    print_test_summary("fb_prim_transform_if_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
