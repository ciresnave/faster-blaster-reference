#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_transpose_scale_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_transpose_scale_d basic");
    TEST_CASE("fb_tensor_transpose_scale_d rejects invalid arguments");

    const int shape[2] = {2, 2};
    const double input[4] = {1.0, 2.0, 3.0, 4.0};
    double output[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_transpose_scale_d(2, shape, NULL, 0, 1, 2.0, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale_d rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_transpose_scale_d(2, shape, input, 0, 1, 2.0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale_d rejects null output");
    ASSERT_EQ_INT((int)fb_tensor_transpose_scale_d(2, shape, input, -1, 1, 2.0, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_scale_d rejects invalid dimension");
}

static void test_fb_tensor_transpose_scale_d_transposes_then_scales(void) {
    TEST_CASE("fb_tensor_transpose_scale_d transposes then scales");

    const int shape[2] = {2, 2};
    const double input[4] = {1.0, 2.0, 3.0, 4.0};
    double output[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_transpose_scale_d(2, shape, input, 0, 1, 2.0, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_transpose_scale_d status");
    ASSERT_EQ_DBL(output[0], 2.0, 1e-12, "fb_tensor_transpose_scale_d output[0]");
    ASSERT_EQ_DBL(output[1], 6.0, 1e-12, "fb_tensor_transpose_scale_d output[1]");
    ASSERT_EQ_DBL(output[2], 4.0, 1e-12, "fb_tensor_transpose_scale_d output[2]");
    ASSERT_EQ_DBL(output[3], 8.0, 1e-12, "fb_tensor_transpose_scale_d output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_transpose_scale_d_rejects_invalid_args();
    test_fb_tensor_transpose_scale_d_transposes_then_scales();
    print_test_summary("fb_tensor_transpose_scale_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
