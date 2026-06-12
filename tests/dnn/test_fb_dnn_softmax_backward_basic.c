#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_softmax_backward_balanced_case(void) {
    TEST_CASE("fb_dnn_softmax_backward computes the Jacobian-vector product");

    const float output[2] = {0.5F, 0.5F};
    const float grad_out[2] = {1.0F, 0.0F};
    float grad_input[2] = {0.0F, 0.0F};

    fb_status_t status = fb_dnn_softmax_backward(1, 2, output, grad_out, grad_input);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_softmax_backward status");
    ASSERT_EQ_FLT(grad_input[0], 0.25F, 1e-6F, "softmax backward first value");
    ASSERT_EQ_FLT(grad_input[1], -0.25F, 1e-6F, "softmax backward second value");
}

static void test_fb_dnn_softmax_backward_invalid_args(void) {
    TEST_CASE("fb_dnn_softmax_backward rejects invalid arguments");

    const float output[1] = {1.0F};
    const float grad_out[1] = {1.0F};
    float grad_input[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_softmax_backward(1, 1, NULL, grad_out, grad_input),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_softmax_backward rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_softmax_backward(1, 1, output, NULL, grad_input),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_softmax_backward rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_softmax_backward(1, 1, output, grad_out, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_softmax_backward rejects null grad_input");
}

int main(void) {
    TEST_SUITE("fb_dnn_softmax_backward basic");
    reset_test_stats();

    test_fb_dnn_softmax_backward_balanced_case();
    test_fb_dnn_softmax_backward_invalid_args();

    print_test_summary("fb_dnn_softmax_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}