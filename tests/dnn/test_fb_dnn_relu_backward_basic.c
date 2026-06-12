#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_relu_backward_basic(void) {
    TEST_CASE("fb_dnn_relu_backward passes gradients only through positive inputs");

    const float input[4] = {-1.0f, 0.5f, -0.1f, 2.0f};
    const float grad_out[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float grad_in[4] = {0.0f};

    fb_status_t status = fb_dnn_relu_backward(4, input, grad_out, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_relu_backward status");
    ASSERT_EQ_FLT(grad_in[0], 0.0f, 1e-6f, "relu backward elem0");
    ASSERT_EQ_FLT(grad_in[1], 2.0f, 1e-6f, "relu backward elem1");
    ASSERT_EQ_FLT(grad_in[2], 0.0f, 1e-6f, "relu backward elem2");
    ASSERT_EQ_FLT(grad_in[3], 4.0f, 1e-6f, "relu backward elem3");
}

static void test_fb_dnn_relu_backward_zero_boundary(void) {
    TEST_CASE("fb_dnn_relu_backward treats zero input as blocked gradient");

    const float input[1] = {0.0f};
    const float grad_out[1] = {5.0f};
    float grad_in[1] = {1.0f};

    fb_status_t status = fb_dnn_relu_backward(1, input, grad_out, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_relu_backward zero boundary status");
    ASSERT_EQ_FLT(grad_in[0], 0.0f, 1e-6f, "relu backward zero boundary");
}

static void test_fb_dnn_relu_backward_invalid_args(void) {
    TEST_CASE("fb_dnn_relu_backward rejects invalid arguments");

    const float input[1] = {1.0f};
    const float grad_out[1] = {1.0f};
    float grad_in[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_relu_backward(1, NULL, grad_out, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu_backward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_relu_backward(1, input, NULL, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu_backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_dnn_relu_backward(1, input, grad_out, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu_backward rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_relu_backward(0, input, grad_out, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu_backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_relu_backward basic");
    reset_test_stats();

    test_fb_dnn_relu_backward_basic();
    test_fb_dnn_relu_backward_zero_boundary();
    test_fb_dnn_relu_backward_invalid_args();

    print_test_summary("fb_dnn_relu_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}