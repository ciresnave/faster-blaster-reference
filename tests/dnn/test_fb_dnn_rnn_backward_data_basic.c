#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_rnn_backward_data_uses_input_and_recurrent_weights(void) {
    TEST_CASE("fb_dnn_rnn_backward_data accumulates gradients through input and recurrent weights");

    const float grad_out[1] = {3.0F};
    const float weights[3] = {2.0F, 4.0F, 0.0F};
    float grad_input[1] = {0.0F};
    float grad_hidden[1] = {5.0F};

    fb_status_t status = fb_dnn_rnn_backward_data(1, 1, 1, 1, grad_out, weights, grad_input, grad_hidden);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_rnn_backward_data status");
    ASSERT_EQ_FLT(grad_input[0], 16.0F, 1e-6F, "fb_dnn_rnn_backward_data grad_input");
    ASSERT_EQ_FLT(grad_hidden[0], 32.0F, 1e-6F, "fb_dnn_rnn_backward_data grad_hidden");
}

static void test_fb_dnn_rnn_backward_data_invalid_args(void) {
    TEST_CASE("fb_dnn_rnn_backward_data rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    const float weights[3] = {0.0F, 0.0F, 0.0F};
    float grad_input[1] = {0.0F};
    float grad_hidden[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_rnn_backward_data(1, 1, 1, 1, NULL, weights, grad_input, grad_hidden),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_backward_data rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_rnn_backward_data(1, 1, 1, 1, grad_out, NULL, grad_input, grad_hidden),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_backward_data rejects null weights");
}

int main(void) {
    TEST_SUITE("fb_dnn_rnn_backward_data basic");
    reset_test_stats();

    test_fb_dnn_rnn_backward_data_uses_input_and_recurrent_weights();
    test_fb_dnn_rnn_backward_data_invalid_args();

    print_test_summary("fb_dnn_rnn_backward_data basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}