#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_scale_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_scale_d basic");
    TEST_CASE("fb_tensor_scale_d rejects invalid arguments");

    const int shape[2] = {2, 2};

    ASSERT_EQ_INT((int)fb_tensor_scale_d(2, shape, 2.0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_scale_d rejects null tensor");
}

static void test_fb_tensor_scale_d_scales_in_place(void) {
    TEST_CASE("fb_tensor_scale_d scales in place");

    const int shape[2] = {2, 2};
    const double expected[4] = {0.5, -1.0, 2.0, -3.0};
    double tensor[4] = {1.0, -2.0, 4.0, -6.0};

    ASSERT_EQ_INT((int)fb_tensor_scale_d(2, shape, 0.5, tensor),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_scale_d status");
    ASSERT_EQ_DBL(tensor[0], expected[0], 1e-12, "fb_tensor_scale_d output[0]");
    ASSERT_EQ_DBL(tensor[1], expected[1], 1e-12, "fb_tensor_scale_d output[1]");
    ASSERT_EQ_DBL(tensor[2], expected[2], 1e-12, "fb_tensor_scale_d output[2]");
    ASSERT_EQ_DBL(tensor[3], expected[3], 1e-12, "fb_tensor_scale_d output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_scale_d_rejects_invalid_args();
    test_fb_tensor_scale_d_scales_in_place();
    print_test_summary("fb_tensor_scale_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}