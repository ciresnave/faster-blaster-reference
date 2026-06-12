#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_gru_backward_zero_weight_case_routes_gradient_to_new_gate(void) {
    TEST_SUITE("fb_gru_backward basic");
    TEST_CASE("fb_gru_backward accumulates the expected new-gate gradient in the zero-weight case");

    const float grad_out[1] = {1.0F};
    const float input[1] = {1.0F};
    const float weights[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float grad_input[1] = {0.0F};
    float grad_weights[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float grad_bias[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_gru_backward(grad_out, NULL, input, NULL, weights, NULL,
                                       grad_input, NULL, grad_weights, grad_bias,
                                       1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_gru_backward status");
    ASSERT_EQ_FLT(grad_input[0], 0.0F, 1e-6F, "fb_gru_backward grad_input");
    ASSERT_EQ_FLT(grad_weights[4], 0.5F, 1e-6F, "fb_gru_backward new-gate input weight grad");
    ASSERT_EQ_FLT(grad_bias[2], 0.5F, 1e-6F, "fb_gru_backward new-gate bias grad");
}

static void test_fb_gru_backward_invalid_args(void) {
    TEST_CASE("fb_gru_backward rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    const float input[1] = {1.0F};
    const float weights[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float grad_input[1] = {0.0F};
    float grad_weights[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_gru_backward(NULL, NULL, input, NULL, weights, NULL,
                                       grad_input, NULL, grad_weights, NULL,
                                       1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_gru_backward rejects null grad_output");
    ASSERT_EQ_INT((int)fb_gru_backward(grad_out, NULL, NULL, NULL, weights, NULL,
                                       grad_input, NULL, grad_weights, NULL,
                                       1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_gru_backward rejects null input");
}

int main(void) {
    reset_test_stats();
    test_fb_gru_backward_zero_weight_case_routes_gradient_to_new_gate();
    test_fb_gru_backward_invalid_args();
    print_test_summary("fb_gru_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}