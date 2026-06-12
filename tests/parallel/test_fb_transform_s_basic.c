#include "fb_parallel.h"
#include "test_common.h"

static float transform_square_minus_half(float value) {
    return (value * value) - 0.5f;
}

static void test_fb_transform_s_applies_callback_elementwise(void) {
    TEST_CASE("fb_transform_s applies a unary callback to every element");

    const float x[3] = {-2.0f, 0.5f, 3.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_transform_s(3, x, y, transform_square_minus_half),
                  (int)FB_STATUS_SUCCESS,
                  "fb_transform_s status");
    ASSERT_EQ_FLT(y[0], 3.5f, 1e-6f, "fb_transform_s output[0]");
    ASSERT_EQ_FLT(y[1], -0.25f, 1e-6f, "fb_transform_s output[1]");
    ASSERT_EQ_FLT(y[2], 8.5f, 1e-6f, "fb_transform_s output[2]");
}

int main(void) {
    TEST_SUITE("fb_transform_s basic");
    reset_test_stats();

    test_fb_transform_s_applies_callback_elementwise();

    print_test_summary("fb_transform_s basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}