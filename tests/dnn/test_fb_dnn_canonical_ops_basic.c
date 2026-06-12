#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static void test_fb_rnn_forward(void) {
    float input[] = {2.0f};
    float w_ih[] = {1.0f};
    float w_hh[] = {0.0f};
    float output[1] = {0.0f};
    float h_n[1] = {0.0f};

    fb_status_t status = fb_rnn_forward(input, NULL, w_ih, w_hh, NULL, output, h_n, 1, 1, 1, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rnn_forward status");
    ASSERT_EQ_FLT(output[0], tanhf(2.0f), 1e-5f, "fb_rnn_forward output");
    ASSERT_EQ_FLT(h_n[0], tanhf(2.0f), 1e-5f, "fb_rnn_forward hidden");
}

static void test_fb_lstm_forward(void) {
    float input[] = {1.0f};
    float weights[8] = {0.0f};
    float output[1] = {1.0f};
    float h_n[1] = {1.0f};
    float c_n[1] = {1.0f};

    fb_status_t status = fb_lstm_forward(input, NULL, NULL, weights, NULL, output, h_n, c_n, 1, 1, 1, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_lstm_forward status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "fb_lstm_forward output");
    ASSERT_EQ_FLT(h_n[0], 0.0f, 1e-6f, "fb_lstm_forward hidden");
    ASSERT_EQ_FLT(c_n[0], 0.0f, 1e-6f, "fb_lstm_forward cell");
}

static void assert_attention_output(const float *output, const char *name_prefix) {
    const float scale = 1.0f / sqrtf(2.0f);
    const float e = expf(scale);
    const float weight_diag = e / (e + 1.0f);
    const float weight_off = 1.0f / (e + 1.0f);
    const float expected0 = weight_diag * 1.0f + weight_off * 3.0f;
    const float expected1 = weight_diag * 2.0f + weight_off * 4.0f;
    const float expected2 = weight_off * 1.0f + weight_diag * 3.0f;
    const float expected3 = weight_off * 2.0f + weight_diag * 4.0f;

    ASSERT_EQ_FLT(output[0], expected0, 1e-5f, name_prefix);
    ASSERT_EQ_FLT(output[1], expected1, 1e-5f, name_prefix);
    ASSERT_EQ_FLT(output[2], expected2, 1e-5f, name_prefix);
    ASSERT_EQ_FLT(output[3], expected3, 1e-5f, name_prefix);
}

static void test_fb_scaled_dot_product_attention(void) {
    float q[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float k_mat[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float v_mat[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_scaled_dot_product_attention(q, k_mat, v_mat, output, 1, 1, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_scaled_dot_product_attention status");
    assert_attention_output(output, "fb_scaled_dot_product_attention output");
}

static void test_fb_multi_head_attention(void) {
    float q[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float k_mat[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float v_mat[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_multi_head_attention(q, k_mat, v_mat, NULL, NULL, NULL, NULL, output, 1, 2, 2, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_multi_head_attention status");
    assert_attention_output(output, "fb_multi_head_attention output");
}

int main(void) {
    printf("=== fb_dnn canonical ops basic tests ===\n");

    test_fb_rnn_forward();
    test_fb_lstm_forward();
    test_fb_scaled_dot_product_attention();
    test_fb_multi_head_attention();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}