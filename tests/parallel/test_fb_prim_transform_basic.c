#include "fb_prim.h"
#include "test_common.h"

static float square_value(float x) {
    return x * x;
}

int main(void) {
    TEST_SUITE("fb_prim_transform_basic");

    TEST_CASE("fb_prim_transform applies the unary callback to every element");
    float input[4] = {-2.0F, -1.0F, 0.0F, 3.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_transform(4, input, output, square_value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_transform status");
    ASSERT_EQ_FLT(output[0], 4.0F, 1e-6F, "fb_prim_transform out[0]");
    ASSERT_EQ_FLT(output[1], 1.0F, 1e-6F, "fb_prim_transform out[1]");
    ASSERT_EQ_FLT(output[2], 0.0F, 1e-6F, "fb_prim_transform out[2]");
    ASSERT_EQ_FLT(output[3], 9.0F, 1e-6F, "fb_prim_transform out[3]");

    TEST_CASE("fb_prim_transform invalid n = 0 and NULL op return invalid");
    status = fb_prim_transform(0, input, output, square_value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_transform n = 0 invalid");
    status = fb_prim_transform(4, input, output, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_transform NULL op invalid");

    print_test_summary("fb_prim_transform_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
