#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static void test_fb_dnn_rnn_forward_uses_weight_layout_and_bias(void) {
    TEST_CASE("fb_dnn_rnn_forward applies the wrapper weight layout to a one-step tanh RNN");

    const float input[1] = {0.0F};
    const float hidden[1] = {0.0F};
    const float weights[3] = {0.0F, 0.0F, 1.0F};
    float output[1] = {0.0F};
    float new_hidden[1] = {0.0F};
    const float expected = tanhf(1.0F);

    fb_status_t status = fb_dnn_rnn_forward(1, 1, 1, 1, input, hidden, weights, output, new_hidden);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_rnn_forward status");
    ASSERT_EQ_FLT(output[0], expected, 1e-6F, "fb_dnn_rnn_forward output");
    ASSERT_EQ_FLT(new_hidden[0], expected, 1e-6F, "fb_dnn_rnn_forward new hidden");
}

static void test_fb_dnn_rnn_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_rnn_forward rejects invalid arguments");

    const float input[1] = {0.0F};
    const float hidden[1] = {0.0F};
    const float weights[3] = {0.0F, 0.0F, 0.0F};
    float output[1] = {0.0F};
    float new_hidden[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_rnn_forward(1, 1, 1, 1, input, hidden, NULL, output, new_hidden),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_forward rejects null weights");
    ASSERT_EQ_INT((int)fb_dnn_rnn_forward(1, 1, 1, 1, NULL, hidden, weights, output, new_hidden),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_rnn_forward rejects null input");
}

int main(void) {
    TEST_SUITE("fb_dnn_rnn_forward basic");
    reset_test_stats();

    test_fb_dnn_rnn_forward_uses_weight_layout_and_bias();
    test_fb_dnn_rnn_forward_invalid_args();

    print_test_summary("fb_dnn_rnn_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}