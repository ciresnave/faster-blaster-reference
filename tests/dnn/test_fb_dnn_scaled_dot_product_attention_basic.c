#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_scaled_dot_product_attention_single_token_passthrough(void) {
    TEST_CASE("fb_dnn_scaled_dot_product_attention reduces to V when the sequence length is one");

    const float q[1] = {2.0F};
    const float k_mat[1] = {3.0F};
    const float v_mat[1] = {5.0F};
    float output[1] = {0.0F};

    fb_status_t status = fb_dnn_scaled_dot_product_attention(1, 1, 1, 1, q, k_mat, v_mat, NULL, 0.0F, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_scaled_dot_product_attention status");
    ASSERT_EQ_FLT(output[0], 5.0F, 1e-6F, "fb_dnn_scaled_dot_product_attention output");
}

static void test_fb_dnn_scaled_dot_product_attention_invalid_args(void) {
    TEST_CASE("fb_dnn_scaled_dot_product_attention rejects invalid arguments");

    const float q[1] = {1.0F};
    const float k_mat[1] = {1.0F};
    const float v_mat[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_scaled_dot_product_attention(1, 1, 1, 1, NULL, k_mat, v_mat, NULL, 0.0F, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_scaled_dot_product_attention rejects null Q");
    ASSERT_EQ_INT((int)fb_dnn_scaled_dot_product_attention(1, 1, 1, 1, q, k_mat, v_mat, NULL, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_scaled_dot_product_attention rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_scaled_dot_product_attention basic");
    reset_test_stats();

    test_fb_dnn_scaled_dot_product_attention_single_token_passthrough();
    test_fb_dnn_scaled_dot_product_attention_invalid_args();

    print_test_summary("fb_dnn_scaled_dot_product_attention basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}