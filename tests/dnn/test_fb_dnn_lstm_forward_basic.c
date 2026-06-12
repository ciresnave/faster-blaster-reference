#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_lstm_forward_zero_weights_keep_zero_state(void) {
    TEST_CASE("fb_dnn_lstm_forward keeps zero state with zero weights and zero inputs");

    const float input[1] = {0.0F};
    const float hidden[1] = {0.0F};
    const float cell[1] = {0.0F};
    const float weights[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float output[1] = {1.0F};
    float new_hidden[1] = {1.0F};
    float new_cell[1] = {1.0F};

    fb_status_t status = fb_dnn_lstm_forward(1, 1, 1, 1, input, hidden, cell, weights,
                                             output, new_hidden, new_cell);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_lstm_forward status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_dnn_lstm_forward output");
    ASSERT_EQ_FLT(new_hidden[0], 0.0F, 1e-6F, "fb_dnn_lstm_forward new hidden");
    ASSERT_EQ_FLT(new_cell[0], 0.0F, 1e-6F, "fb_dnn_lstm_forward new cell");
}

static void test_fb_dnn_lstm_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_lstm_forward rejects invalid arguments");

    const float input[1] = {0.0F};
    const float hidden[1] = {0.0F};
    const float cell[1] = {0.0F};
    const float weights[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float output[1] = {0.0F};
    float new_hidden[1] = {0.0F};
    float new_cell[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_lstm_forward(1, 1, 1, 1, NULL, hidden, cell, weights, output, new_hidden, new_cell),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_lstm_forward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_lstm_forward(1, 1, 1, 1, input, hidden, cell, NULL, output, new_hidden, new_cell),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_lstm_forward rejects null weights");
}

int main(void) {
    TEST_SUITE("fb_dnn_lstm_forward basic");
    reset_test_stats();

    test_fb_dnn_lstm_forward_zero_weights_keep_zero_state();
    test_fb_dnn_lstm_forward_invalid_args();

    print_test_summary("fb_dnn_lstm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}