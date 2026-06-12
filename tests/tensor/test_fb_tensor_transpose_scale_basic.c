#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_transpose_scale_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_transpose_scale basic");
    TEST_CASE("fb_tensor_transpose_scale rejects invalid arguments");

    const int shape[2] = {2, 3};
    const float input[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float output[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_transpose_scale(2, shape, NULL, 0, 1, 2.0f, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_transpose_scale(2, shape, input, 0, 1, 2.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale rejects null output");
    ASSERT_EQ_INT((int)fb_tensor_transpose_scale(2, shape, input, -1, 1, 2.0f, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale rejects invalid dim1");
    ASSERT_EQ_INT((int)fb_tensor_transpose_scale(2, shape, input, 0, 2, 2.0f, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale rejects invalid dim2");
}

static void test_fb_tensor_transpose_scale_transposes_then_scales(void) {
    TEST_CASE("fb_tensor_transpose_scale transposes then scales");

    const int shape[2] = {2, 3};
    const float input[6] = {
        1.0f, 2.0f, 3.0f,
        4.0f, 5.0f, 6.0f
    };
    float output[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_transpose_scale(2, shape, input, 0, 1, 0.5f, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_transpose_scale status");
    ASSERT_EQ_FLT(output[0], 0.5f, 1e-5f, "fb_tensor_transpose_scale output[0]");
    ASSERT_EQ_FLT(output[1], 2.0f, 1e-5f, "fb_tensor_transpose_scale output[1]");
    ASSERT_EQ_FLT(output[2], 1.0f, 1e-5f, "fb_tensor_transpose_scale output[2]");
    ASSERT_EQ_FLT(output[3], 2.5f, 1e-5f, "fb_tensor_transpose_scale output[3]");
    ASSERT_EQ_FLT(output[4], 1.5f, 1e-5f, "fb_tensor_transpose_scale output[4]");
    ASSERT_EQ_FLT(output[5], 3.0f, 1e-5f, "fb_tensor_transpose_scale output[5]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_transpose_scale_rejects_invalid_arguments();
    test_fb_tensor_transpose_scale_transposes_then_scales();
    print_test_summary("fb_tensor_transpose_scale basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}