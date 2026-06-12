#include "fb_parallel.h"
#include "test_common.h"

static double transform_square_plus_half(double value) {
    return (value * value) + 0.5;
}

static void test_fb_transform_d_applies_callback_elementwise(void) {
    TEST_CASE("fb_transform_d applies a unary callback to every element");

    const double x[3] = {2.0, -0.5, 3.75};
    double y[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_transform_d(3, x, y, transform_square_plus_half),
                  (int)FB_STATUS_SUCCESS,
                  "fb_transform_d status");
    ASSERT_EQ_DBL(y[0], 4.5, 1e-12, "fb_transform_d output[0]");
    ASSERT_EQ_DBL(y[1], 0.75, 1e-12, "fb_transform_d output[1]");
    ASSERT_EQ_DBL(y[2], 14.5625, 1e-12, "fb_transform_d output[2]");
}

int main(void) {
    TEST_SUITE("fb_transform_d basic");
    reset_test_stats();

    test_fb_transform_d_applies_callback_elementwise();

    print_test_summary("fb_transform_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}