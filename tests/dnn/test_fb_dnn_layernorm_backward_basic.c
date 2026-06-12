#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_layernorm_backward_symmetric_gradient_case(void) {
    TEST_CASE("fb_dnn_layernorm_backward computes exact gradients for a two-element feature vector");

    const float input[2] = {1.0F, 3.0F};
    const float grad_out[2] = {1.0F, 1.0F};
    float grad_input[2] = {0.0F, 0.0F};
    float grad_gamma[2] = {0.0F, 0.0F};
    float grad_beta[2] = {0.0F, 0.0F};

    fb_status_t status = fb_dnn_layernorm_backward(1, 2, input, grad_out, NULL, 0.0F,
                                                   grad_input, grad_gamma, grad_beta);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_layernorm_backward status");
    ASSERT_EQ_FLT(grad_input[0], 0.0F, 1e-6F, "layernorm backward first grad_input");
    ASSERT_EQ_FLT(grad_input[1], 0.0F, 1e-6F, "layernorm backward second grad_input");
    ASSERT_EQ_FLT(grad_gamma[0], -1.0F, 1e-6F, "layernorm backward first grad_gamma");
    ASSERT_EQ_FLT(grad_gamma[1], 1.0F, 1e-6F, "layernorm backward second grad_gamma");
    ASSERT_EQ_FLT(grad_beta[0], 1.0F, 1e-6F, "layernorm backward first grad_beta");
    ASSERT_EQ_FLT(grad_beta[1], 1.0F, 1e-6F, "layernorm backward second grad_beta");
}

static void test_fb_dnn_layernorm_backward_invalid_args(void) {
    TEST_CASE("fb_dnn_layernorm_backward rejects invalid arguments");

    const float input[1] = {1.0F};
    const float grad_out[1] = {1.0F};
    float grad_input[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_layernorm_backward(1, 1, NULL, grad_out, NULL, 0.0F, grad_input, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "layernorm backward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_layernorm_backward(1, 1, input, NULL, NULL, 0.0F, grad_input, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "layernorm backward rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_layernorm_backward(1, 1, input, grad_out, NULL, 0.0F, NULL, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "layernorm backward rejects null grad_input");
}

int main(void) {
    TEST_SUITE("fb_dnn_layernorm_backward basic");
    reset_test_stats();

    test_fb_dnn_layernorm_backward_symmetric_gradient_case();
    test_fb_dnn_layernorm_backward_invalid_args();

    print_test_summary("fb_dnn_layernorm_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}