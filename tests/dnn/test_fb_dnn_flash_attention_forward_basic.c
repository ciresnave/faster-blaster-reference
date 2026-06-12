#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_flash_attention_forward_single_token_passthrough(void) {
    TEST_CASE("fb_dnn_flash_attention_forward reduces to V when the sequence length is one");

    const float q[1] = {2.0F};
    const float k_mat[1] = {3.0F};
    const float v_mat[1] = {7.0F};
    float output[1] = {0.0F};

    fb_status_t status = fb_dnn_flash_attention_forward(1, 1, 1, 1, q, k_mat, v_mat, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_flash_attention_forward status");
    ASSERT_EQ_FLT(output[0], 7.0F, 1e-6F, "fb_dnn_flash_attention_forward output");
}

static void test_fb_dnn_flash_attention_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_flash_attention_forward rejects invalid arguments");

    const float q[1] = {1.0F};
    const float k_mat[1] = {1.0F};
    const float v_mat[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_flash_attention_forward(1, 1, 1, 1, NULL, k_mat, v_mat, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_flash_attention_forward rejects null Q");
    ASSERT_EQ_INT((int)fb_dnn_flash_attention_forward(1, 1, 1, 1, q, k_mat, v_mat, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_flash_attention_forward rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_flash_attention_forward basic");
    reset_test_stats();

    test_fb_dnn_flash_attention_forward_single_token_passthrough();
    test_fb_dnn_flash_attention_forward_invalid_args();

    print_test_summary("fb_dnn_flash_attention_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}