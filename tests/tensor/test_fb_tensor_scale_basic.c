#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_scale_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_scale basic");
    TEST_CASE("fb_tensor_scale rejects invalid arguments");

    const int shape[2] = {2, 2};

    ASSERT_EQ_INT((int)fb_tensor_scale(2, shape, 2.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_scale rejects null tensor");
}

static void test_fb_tensor_scale_scales_in_place(void) {
    TEST_CASE("fb_tensor_scale scales in place");

    const int shape[2] = {2, 2};
    const float expected[4] = {0.5f, -1.0f, 2.0f, -3.0f};
    float tensor[4] = {1.0f, -2.0f, 4.0f, -6.0f};

    ASSERT_EQ_INT((int)fb_tensor_scale(2, shape, 0.5f, tensor),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_scale status");
    ASSERT_EQ_FLT(tensor[0], expected[0], 1e-6f, "fb_tensor_scale output[0]");
    ASSERT_EQ_FLT(tensor[1], expected[1], 1e-6f, "fb_tensor_scale output[1]");
    ASSERT_EQ_FLT(tensor[2], expected[2], 1e-6f, "fb_tensor_scale output[2]");
    ASSERT_EQ_FLT(tensor[3], expected[3], 1e-6f, "fb_tensor_scale output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_scale_rejects_invalid_args();
    test_fb_tensor_scale_scales_in_place();
    print_test_summary("fb_tensor_scale basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}