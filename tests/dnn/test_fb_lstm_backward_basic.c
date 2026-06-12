#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_lstm_backward_zero_weight_case_routes_gradient_to_candidate_gate(void) {
    TEST_SUITE("fb_lstm_backward basic");
    TEST_CASE("fb_lstm_backward accumulates the expected candidate-gate gradient in the zero-weight case");

    const float grad_out[1] = {1.0F};
    const float input[1] = {1.0F};
    const float weights[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float grad_input[1] = {0.0F};
    float grad_weights[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float grad_bias[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_lstm_backward(grad_out, NULL, NULL, input, NULL, NULL, weights, NULL,
                                        grad_input, NULL, NULL, grad_weights, grad_bias,
                                        1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_lstm_backward status");
    ASSERT_EQ_FLT(grad_input[0], 0.0F, 1e-6F, "fb_lstm_backward grad_input");
    ASSERT_EQ_FLT(grad_weights[4], 0.25F, 1e-6F, "fb_lstm_backward candidate-gate input weight grad");
    ASSERT_EQ_FLT(grad_bias[2], 0.25F, 1e-6F, "fb_lstm_backward candidate-gate bias grad");
}

static void test_fb_lstm_backward_invalid_args(void) {
    TEST_CASE("fb_lstm_backward rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    const float input[1] = {1.0F};
    const float weights[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float grad_input[1] = {0.0F};
    float grad_weights[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_lstm_backward(NULL, NULL, NULL, input, NULL, NULL, weights, NULL,
                                        grad_input, NULL, NULL, grad_weights, NULL,
                                        1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_lstm_backward rejects null grad_output");
    ASSERT_EQ_INT((int)fb_lstm_backward(grad_out, NULL, NULL, NULL, NULL, NULL, weights, NULL,
                                        grad_input, NULL, NULL, grad_weights, NULL,
                                        1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_lstm_backward rejects null input");
    ASSERT_EQ_INT((int)fb_lstm_backward(grad_out, NULL, NULL, input, NULL, NULL, NULL, NULL,
                                        grad_input, NULL, NULL, grad_weights, NULL,
                                        1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_lstm_backward rejects null weights");
}

int main(void) {
    reset_test_stats();
    test_fb_lstm_backward_zero_weight_case_routes_gradient_to_candidate_gate();
    test_fb_lstm_backward_invalid_args();
    print_test_summary("fb_lstm_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
