#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_lstm_forward_zero_weights_clear_hidden_and_cell(void) {
    TEST_SUITE("fb_lstm_forward basic");
    TEST_CASE("fb_lstm_forward drives hidden and cell state to zero with zero weights");

    const float input[1] = {1.0f};
    const float weights[8] = {0.0f};
    float output[1] = {1.0f};
    float h_n[1] = {1.0f};
    float c_n[1] = {1.0f};

    ASSERT_EQ_INT((int)fb_lstm_forward(input, NULL, NULL, weights, NULL, output, h_n, c_n, 1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_lstm_forward status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "fb_lstm_forward output");
    ASSERT_EQ_FLT(h_n[0], 0.0f, 1e-6f, "fb_lstm_forward hidden");
    ASSERT_EQ_FLT(c_n[0], 0.0f, 1e-6f, "fb_lstm_forward cell");
}

int main(void) {
    reset_test_stats();
    test_fb_lstm_forward_zero_weights_clear_hidden_and_cell();
    print_test_summary("fb_lstm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}