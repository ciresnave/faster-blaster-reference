#include "fb_parallel.h"
#include "test_common.h"

static float transform2_blend_s(float left, float right) {
    return left + (2.0f * right);
}

static void test_fb_transform2_s_applies_binary_callback_elementwise(void) {
    TEST_CASE("fb_transform2_s applies a binary callback to paired elements");

    const float x[3] = {1.0f, -2.0f, 0.5f};
    const float z[3] = {3.0f, 4.0f, -1.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_transform2_s(3, x, z, y, transform2_blend_s),
                  (int)FB_STATUS_SUCCESS,
                  "fb_transform2_s status");
    ASSERT_EQ_FLT(y[0], 7.0f, 1e-6f, "fb_transform2_s output[0]");
    ASSERT_EQ_FLT(y[1], 6.0f, 1e-6f, "fb_transform2_s output[1]");
    ASSERT_EQ_FLT(y[2], -1.5f, 1e-6f, "fb_transform2_s output[2]");
}

int main(void) {
    TEST_SUITE("fb_transform2_s basic");
    reset_test_stats();

    test_fb_transform2_s_applies_binary_callback_elementwise();

    print_test_summary("fb_transform2_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}