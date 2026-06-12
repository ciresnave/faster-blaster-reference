#include "fb_parallel.h"
#include "test_common.h"

static double transform2_blend_d(double left, double right) {
    return (0.5 * left) + right;
}

static void test_fb_transform2_d_applies_binary_callback_elementwise(void) {
    TEST_CASE("fb_transform2_d applies a binary callback to paired elements");

    const double x[3] = {2.0, -4.0, 1.5};
    const double z[3] = {1.0, 3.0, -2.0};
    double y[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_transform2_d(3, x, z, y, transform2_blend_d),
                  (int)FB_STATUS_SUCCESS,
                  "fb_transform2_d status");
    ASSERT_EQ_DBL(y[0], 2.0, 1e-12, "fb_transform2_d output[0]");
    ASSERT_EQ_DBL(y[1], 1.0, 1e-12, "fb_transform2_d output[1]");
    ASSERT_EQ_DBL(y[2], -1.25, 1e-12, "fb_transform2_d output[2]");
}

int main(void) {
    TEST_SUITE("fb_transform2_d basic");
    reset_test_stats();

    test_fb_transform2_d_applies_binary_callback_elementwise();

    print_test_summary("fb_transform2_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}