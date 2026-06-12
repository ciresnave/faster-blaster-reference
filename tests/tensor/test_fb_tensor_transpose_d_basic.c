#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_transpose_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_transpose_d basic");
    TEST_CASE("fb_tensor_transpose_d rejects invalid arguments");

    const int shape[2] = {2, 3};
    const double input[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double output[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_transpose_d(2, shape, NULL, 0, 1, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_d rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_transpose_d(2, shape, input, 0, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_d rejects null output");
    ASSERT_EQ_INT((int)fb_tensor_transpose_d(2, shape, input, -1, 1, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_d rejects negative dimension");
    ASSERT_EQ_INT((int)fb_tensor_transpose_d(2, shape, input, 0, 2, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_transpose_d rejects out-of-range dimension");
}

static void test_fb_tensor_transpose_d_swaps_selected_axes(void) {
    TEST_CASE("fb_tensor_transpose_d swaps selected axes");

    const int shape[2] = {2, 3};
    const double input[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    const double expected[6] = {1.0, 4.0, 2.0, 5.0, 3.0, 6.0};
    double output[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_transpose_d(2, shape, input, 0, 1, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_transpose_d status");
    ASSERT_EQ_DBL(output[0], expected[0], 1e-12, "fb_tensor_transpose_d output[0]");
    ASSERT_EQ_DBL(output[1], expected[1], 1e-12, "fb_tensor_transpose_d output[1]");
    ASSERT_EQ_DBL(output[2], expected[2], 1e-12, "fb_tensor_transpose_d output[2]");
    ASSERT_EQ_DBL(output[3], expected[3], 1e-12, "fb_tensor_transpose_d output[3]");
    ASSERT_EQ_DBL(output[4], expected[4], 1e-12, "fb_tensor_transpose_d output[4]");
    ASSERT_EQ_DBL(output[5], expected[5], 1e-12, "fb_tensor_transpose_d output[5]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_transpose_d_rejects_invalid_args();
    test_fb_tensor_transpose_d_swaps_selected_axes();
    print_test_summary("fb_tensor_transpose_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}