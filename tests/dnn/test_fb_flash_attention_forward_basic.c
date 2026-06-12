#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_flash_attention_forward_single_token_passthrough(void) {
    TEST_SUITE("fb_flash_attention_forward basic");
    TEST_CASE("fb_flash_attention_forward reduces to V when the sequence length is one");

    const float q[1] = {2.0F};
    const float k_mat[1] = {3.0F};
    const float v_mat[1] = {7.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_flash_attention_forward(q, k_mat, v_mat, output, 1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_flash_attention_forward status");
    ASSERT_EQ_FLT(output[0], 7.0F, 1e-6F, "fb_flash_attention_forward output");
}

static void test_fb_flash_attention_forward_invalid_args(void) {
    TEST_CASE("fb_flash_attention_forward rejects invalid arguments");

    const float q[1] = {1.0F};
    const float k_mat[1] = {1.0F};
    const float v_mat[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_flash_attention_forward(NULL, k_mat, v_mat, output, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_flash_attention_forward rejects null Q");
    ASSERT_EQ_INT((int)fb_flash_attention_forward(q, k_mat, v_mat, NULL, 1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_flash_attention_forward rejects null output");
}

int main(void) {
    reset_test_stats();
    test_fb_flash_attention_forward_single_token_passthrough();
    test_fb_flash_attention_forward_invalid_args();
    print_test_summary("fb_flash_attention_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}