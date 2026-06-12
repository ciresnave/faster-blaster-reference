#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_gru_forward_zero_weights_decay_hidden(void) {
    TEST_SUITE("fb_gru_forward basic");
    TEST_CASE("fb_gru_forward falls back to the update-gated hidden state when weights are zero");

    const float input[1] = {0.0F};
    const float hidden[1] = {2.0F};
    const float weights[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float output[1] = {0.0F};
    float new_hidden[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gru_forward(input, hidden, weights, NULL, output, new_hidden, 1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_gru_forward status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "fb_gru_forward output");
    ASSERT_EQ_FLT(new_hidden[0], 1.0F, 1e-6F, "fb_gru_forward new hidden");
}

static void test_fb_gru_forward_invalid_args(void) {
    TEST_CASE("fb_gru_forward rejects invalid arguments");

    const float input[1] = {0.0F};
    const float hidden[1] = {0.0F};
    const float weights[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    float output[1] = {0.0F};
    float new_hidden[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gru_forward(NULL, hidden, weights, NULL, output, new_hidden, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_gru_forward rejects null input");
    ASSERT_EQ_INT((int)fb_gru_forward(input, hidden, NULL, NULL, output, new_hidden, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_gru_forward rejects null weights");
}

int main(void) {
    reset_test_stats();
    test_fb_gru_forward_zero_weights_decay_hidden();
    test_fb_gru_forward_invalid_args();
    print_test_summary("fb_gru_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}