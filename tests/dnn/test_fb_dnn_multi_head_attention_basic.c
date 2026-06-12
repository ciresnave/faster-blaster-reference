#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_multi_head_attention_single_token_passthrough(void) {
    TEST_CASE("fb_dnn_multi_head_attention reduces to the input value for a single-token single-head case");

    const float input[1] = {5.0F};
    const float q_w[1] = {123.0F};
    const float k_w[1] = {456.0F};
    const float v_w[1] = {789.0F};
    float output[1] = {0.0F};

    fb_status_t status = fb_dnn_multi_head_attention(1, 1, 1, 1, input, q_w, k_w, v_w, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_multi_head_attention status");
    ASSERT_EQ_FLT(output[0], 5.0F, 1e-6F, "fb_dnn_multi_head_attention output");
}

static void test_fb_dnn_multi_head_attention_invalid_args(void) {
    TEST_CASE("fb_dnn_multi_head_attention rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_multi_head_attention(1, 1, 1, 1, NULL, NULL, NULL, NULL, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_multi_head_attention rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_multi_head_attention(1, 1, 1, 1, input, NULL, NULL, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_multi_head_attention rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_multi_head_attention basic");
    reset_test_stats();

    test_fb_dnn_multi_head_attention_single_token_passthrough();
    test_fb_dnn_multi_head_attention_invalid_args();

    print_test_summary("fb_dnn_multi_head_attention basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}