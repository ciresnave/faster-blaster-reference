#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_rnn_backward_weights_accumulates_input_and_bias_grads(void) {
    TEST_CASE("fb_dnn_rnn_backward_weights accumulates affine gradients in a one-step case");

    const float input[1] = {2.0F};
    const float hidden[1] = {7.0F};
    const float grad_out[1] = {3.0F};
    float grad_weights[3] = {0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_dnn_rnn_backward_weights(1, 1, 1, 1, input, hidden, grad_out, grad_weights);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_rnn_backward_weights status");
    ASSERT_EQ_FLT(grad_weights[0], 6.0F, 1e-6F, "fb_dnn_rnn_backward_weights dW_ih");
    ASSERT_EQ_FLT(grad_weights[1], 0.0F, 1e-6F, "fb_dnn_rnn_backward_weights dW_hh");
    ASSERT_EQ_FLT(grad_weights[2], 3.0F, 1e-6F, "fb_dnn_rnn_backward_weights db");
}

static void test_fb_dnn_rnn_backward_weights_invalid_args(void) {
    TEST_CASE("fb_dnn_rnn_backward_weights rejects invalid arguments");

    const float input[1] = {1.0F};
    const float hidden[1] = {0.0F};
    const float grad_out[1] = {1.0F};
    float grad_weights[3] = {0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_dnn_rnn_backward_weights(1, 1, 1, 1, NULL, hidden, grad_out, grad_weights),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_backward_weights rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_rnn_backward_weights(1, 1, 1, 1, input, hidden, NULL, grad_weights),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_backward_weights rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_rnn_backward_weights(1, 1, 1, 1, input, hidden, grad_out, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_backward_weights rejects null grad_weights");
}

int main(void) {
    TEST_SUITE("fb_dnn_rnn_backward_weights basic");
    reset_test_stats();

    test_fb_dnn_rnn_backward_weights_accumulates_input_and_bias_grads();
    test_fb_dnn_rnn_backward_weights_invalid_args();

    print_test_summary("fb_dnn_rnn_backward_weights basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}