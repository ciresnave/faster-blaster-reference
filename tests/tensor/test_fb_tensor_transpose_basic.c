#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_transpose_matrix(void) {
    TEST_CASE("fb_tensor_transpose swaps 2D dimensions");

    const int shape[2] = {2, 3};
    const float input[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float output[6] = {0.0f};

    fb_status_t status = fb_tensor_transpose(2, shape, input, 0, 1, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_tensor_transpose 2d status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "transpose[0]");
    ASSERT_EQ_FLT(output[1], 4.0f, 1e-6f, "transpose[1]");
    ASSERT_EQ_FLT(output[2], 2.0f, 1e-6f, "transpose[2]");
    ASSERT_EQ_FLT(output[3], 5.0f, 1e-6f, "transpose[3]");
    ASSERT_EQ_FLT(output[4], 3.0f, 1e-6f, "transpose[4]");
    ASSERT_EQ_FLT(output[5], 6.0f, 1e-6f, "transpose[5]");
}

static void test_fb_tensor_transpose_3d(void) {
    TEST_CASE("fb_tensor_transpose swaps interior 3D axes");

    const int shape[3] = {2, 2, 3};
    const float input[12] = {
        1.0f, 2.0f, 3.0f,
        4.0f, 5.0f, 6.0f,
        7.0f, 8.0f, 9.0f,
        10.0f, 11.0f, 12.0f,
    };
    float output[12] = {0.0f};

    fb_status_t status = fb_tensor_transpose(3, shape, input, 1, 2, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_tensor_transpose 3d status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "transpose3d[0]");
    ASSERT_EQ_FLT(output[1], 4.0f, 1e-6f, "transpose3d[1]");
    ASSERT_EQ_FLT(output[2], 2.0f, 1e-6f, "transpose3d[2]");
    ASSERT_EQ_FLT(output[3], 5.0f, 1e-6f, "transpose3d[3]");
    ASSERT_EQ_FLT(output[4], 3.0f, 1e-6f, "transpose3d[4]");
    ASSERT_EQ_FLT(output[5], 6.0f, 1e-6f, "transpose3d[5]");
    ASSERT_EQ_FLT(output[6], 7.0f, 1e-6f, "transpose3d[6]");
    ASSERT_EQ_FLT(output[7], 10.0f, 1e-6f, "transpose3d[7]");
    ASSERT_EQ_FLT(output[8], 8.0f, 1e-6f, "transpose3d[8]");
    ASSERT_EQ_FLT(output[9], 11.0f, 1e-6f, "transpose3d[9]");
    ASSERT_EQ_FLT(output[10], 9.0f, 1e-6f, "transpose3d[10]");
    ASSERT_EQ_FLT(output[11], 12.0f, 1e-6f, "transpose3d[11]");
}

static void test_fb_tensor_transpose_invalid_args(void) {
    TEST_CASE("fb_tensor_transpose rejects invalid arguments");

    const int shape[2] = {2, 2};
    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f};

    ASSERT_EQ_INT((int)fb_tensor_transpose(2, shape, NULL, 0, 1, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "transpose rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_transpose(2, shape, input, 0, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "transpose rejects null output");
    ASSERT_EQ_INT((int)fb_tensor_transpose(2, shape, input, -1, 1, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "transpose rejects negative dim1");
    ASSERT_EQ_INT((int)fb_tensor_transpose(2, shape, input, 0, 2, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "transpose rejects dim2 out of range");
}

int main(void) {
    TEST_SUITE("fb_tensor_transpose basic");
    reset_test_stats();

    test_fb_tensor_transpose_matrix();
    test_fb_tensor_transpose_3d();
    test_fb_tensor_transpose_invalid_args();

    print_test_summary("fb_tensor_transpose basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}