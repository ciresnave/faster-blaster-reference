#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_flash_attention_backward_single_token_gradients(void) {
    TEST_SUITE("fb_flash_attention_backward basic");
    TEST_CASE("fb_flash_attention_backward sends all gradient to V in a single-token case");

    const float q[1] = {2.0F};
    const float k_mat[1] = {3.0F};
    const float v_mat[1] = {5.0F};
    const float output[1] = {5.0F};
    const float grad_out[1] = {7.0F};
    float grad_q[1] = {1.0F};
    float grad_k[1] = {1.0F};
    float grad_v[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_flash_attention_backward(q, k_mat, v_mat, output, grad_out, grad_q, grad_k, grad_v,
                                                   1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_flash_attention_backward status");
    ASSERT_EQ_FLT(grad_q[0], 0.0F, 1e-6F, "fb_flash_attention_backward grad_q");
    ASSERT_EQ_FLT(grad_k[0], 0.0F, 1e-6F, "fb_flash_attention_backward grad_k");
    ASSERT_EQ_FLT(grad_v[0], 7.0F, 1e-6F, "fb_flash_attention_backward grad_v");
}

static void test_fb_flash_attention_backward_invalid_args(void) {
    TEST_CASE("fb_flash_attention_backward rejects invalid arguments");

    const float q[1] = {1.0F};
    const float k_mat[1] = {1.0F};
    const float v_mat[1] = {1.0F};
    const float output[1] = {1.0F};
    const float grad_out[1] = {1.0F};
    float grad_q[1] = {0.0F};
    float grad_k[1] = {0.0F};
    float grad_v[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_flash_attention_backward(NULL, k_mat, v_mat, output, grad_out, grad_q, grad_k, grad_v,
                                                   1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_flash_attention_backward rejects null Q");
    ASSERT_EQ_INT((int)fb_flash_attention_backward(q, k_mat, v_mat, output, grad_out, grad_q, grad_k, NULL,
                                                   1, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_flash_attention_backward rejects null grad_v");
}

int main(void) {
    reset_test_stats();
    test_fb_flash_attention_backward_single_token_gradients();
    test_fb_flash_attention_backward_invalid_args();
    print_test_summary("fb_flash_attention_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}