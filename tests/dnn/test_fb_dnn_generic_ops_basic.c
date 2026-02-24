#include "fb_dnn.h"
#include "test_common.h"

#include <stdint.h>
#include <string.h>

static void assert_any_status(fb_status_t status, const char *name) {
    ASSERT_TRUE(status == FB_STATUS_SUCCESS || status == FB_STATUS_NOT_SUPPORTED, name);
}

static fb_dnn_conv_desc_t make_conv_desc(void) {
    fb_dnn_conv_desc_t desc;
    memset(&desc, 0, sizeof(desc));
    desc.batch = 1;
    desc.channels = 1;
    desc.height = 4;
    desc.width = 4;
    desc.out_channels = 1;
    desc.kernel_h = 3;
    desc.kernel_w = 3;
    desc.pad_h = 1;
    desc.pad_w = 1;
    desc.stride_h = 1;
    desc.stride_w = 1;
    desc.dilation_h = 1;
    desc.dilation_w = 1;
    desc.groups = 1;
    return desc;
}

static fb_dnn_pool_desc_t make_pool_desc(void) {
    fb_dnn_pool_desc_t desc;
    memset(&desc, 0, sizeof(desc));
    desc.batch = 1;
    desc.channels = 1;
    desc.height = 4;
    desc.width = 4;
    desc.kernel_h = 2;
    desc.kernel_w = 2;
    desc.pad_h = 0;
    desc.pad_w = 0;
    desc.stride_h = 2;
    desc.stride_w = 2;
    return desc;
}

static void test_fb_dnn_conv2d_forward(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv2d_forward(input, weights, output, &desc), "fb_dnn_conv2d_forward");
}

static void test_fb_dnn_conv3d_forward(void) {
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv3d_forward(input, weights, output, 1, 1, 1, 4, 4, 1, 1, 3, 3, 1, 1),
                      "fb_dnn_conv3d_forward");
}

static void test_fb_dnn_conv_grouped(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv_grouped(input, weights, output, &desc), "fb_dnn_conv_grouped");
}

static void test_fb_dnn_conv_depthwise(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv_depthwise(input, weights, output, &desc), "fb_dnn_conv_depthwise");
}

static void test_fb_dnn_conv_dilated(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv_dilated(input, weights, output, &desc), "fb_dnn_conv_dilated");
}

static void test_fb_dnn_conv_transposed(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv_transposed(input, weights, output, &desc), "fb_dnn_conv_transposed");
}

static void test_fb_dnn_conv_backward_data(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float grad_out[16] = {0};
    float weights[9] = {0};
    float grad_input[16] = {0};
    assert_any_status(fb_dnn_conv_backward_data(grad_out, weights, grad_input, &desc), "fb_dnn_conv_backward_data");
}

static void test_fb_dnn_conv_backward_filter(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float grad_out[16] = {0};
    float grad_weights[9] = {0};
    assert_any_status(fb_dnn_conv_backward_filter(input, grad_out, grad_weights, &desc),
                      "fb_dnn_conv_backward_filter");
}

static void test_fb_dnn_conv_backward_bias(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float grad_out[16] = {0};
    float grad_bias[1] = {0};
    assert_any_status(fb_dnn_conv_backward_bias(grad_out, grad_bias, &desc), "fb_dnn_conv_backward_bias");
}

static void test_fb_dnn_conv_find_algorithm(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    int algorithm_id = -1;
    fb_status_t status = fb_dnn_conv_find_algorithm(&desc, &algorithm_id);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv_find_algorithm status");
    ASSERT_TRUE(algorithm_id >= 0, "fb_dnn_conv_find_algorithm id");
}

static void test_fb_dnn_maxpool_forward(void) {
    fb_dnn_pool_desc_t desc = make_pool_desc();
    float input[16] = {0};
    float output[4] = {0};
    int indices[4] = {0};
    assert_any_status(fb_dnn_maxpool_forward(input, output, indices, &desc), "fb_dnn_maxpool_forward");
}

static void test_fb_dnn_avgpool_forward(void) {
    fb_dnn_pool_desc_t desc = make_pool_desc();
    float input[16] = {0};
    float output[4] = {0};
    assert_any_status(fb_dnn_avgpool_forward(input, output, &desc), "fb_dnn_avgpool_forward");
}

static void test_fb_dnn_globalpool(void) {
    float input[16] = {0};
    float output[1] = {0};
    assert_any_status(fb_dnn_globalpool(input, 1, 1, 4, 4, output, 0), "fb_dnn_globalpool");
}

static void test_fb_dnn_adaptivepool(void) {
    float input[16] = {0};
    float output[1] = {0};
    assert_any_status(fb_dnn_adaptivepool(input, 1, 1, 4, 4, output, 1, 1), "fb_dnn_adaptivepool");
}

static void test_fb_dnn_maxpool_backward(void) {
    fb_dnn_pool_desc_t desc = make_pool_desc();
    float input[16] = {0};
    float grad_out[4] = {0};
    int indices[4] = {0};
    float grad_input[16] = {0};
    assert_any_status(fb_dnn_maxpool_backward(input, grad_out, indices, grad_input, &desc), "fb_dnn_maxpool_backward");
}

static void test_fb_dnn_avgpool_backward(void) {
    fb_dnn_pool_desc_t desc = make_pool_desc();
    float grad_out[4] = {0};
    float grad_input[16] = {0};
    assert_any_status(fb_dnn_avgpool_backward(grad_out, grad_input, &desc), "fb_dnn_avgpool_backward");
}

static void test_fb_dnn_relu(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_relu(4, input, output), "fb_dnn_relu");
}

static void test_fb_dnn_leaky_relu(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_leaky_relu(4, input, output, 0.1F), "fb_dnn_leaky_relu");
}

static void test_fb_dnn_elu(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_elu(4, input, output, 1.0F), "fb_dnn_elu");
}

static void test_fb_dnn_gelu(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_gelu(4, input, output), "fb_dnn_gelu");
}

static void test_fb_dnn_swish(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_swish(4, input, output, 1.0F), "fb_dnn_swish");
}

static void test_fb_dnn_mish(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_mish(4, input, output), "fb_dnn_mish");
}

static void test_fb_dnn_sigmoid(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_sigmoid(4, input, output), "fb_dnn_sigmoid");
}

static void test_fb_dnn_tanh(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_tanh(4, input, output), "fb_dnn_tanh");
}

static void test_fb_dnn_softplus(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_softplus(4, input, output), "fb_dnn_softplus");
}

static void test_fb_dnn_relu_backward(void) {
    float input[4] = {-1.0F, 0.0F, 1.0F, 2.0F};
    float grad_out[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float grad_input[4] = {0};
    assert_any_status(fb_dnn_relu_backward(4, input, grad_out, grad_input), "fb_dnn_relu_backward");
}

static void test_fb_dnn_batchnorm_forward_training(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float gamma[2] = {1.0F, 1.0F};
    float beta_norm[2] = {0.0F, 0.0F};
    float output[4] = {0};
    float running_mean[2] = {0};
    float running_var[2] = {1.0F, 1.0F};
    assert_any_status(
        fb_dnn_batchnorm_forward_training(1, 2, 1, 2, input, gamma, beta_norm, 1e-5F, output, running_mean, running_var),
        "fb_dnn_batchnorm_forward_training");
}

static void test_fb_dnn_batchnorm_forward_inference(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float gamma[2] = {1.0F, 1.0F};
    float beta_norm[2] = {0.0F, 0.0F};
    float mean[2] = {0.0F, 0.0F};
    float var[2] = {1.0F, 1.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_batchnorm_forward_inference(1, 2, 1, 2, input, gamma, beta_norm, mean, var, 1e-5F, output),
                      "fb_dnn_batchnorm_forward_inference");
}

static void test_fb_dnn_batchnorm_backward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float grad_out[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float gamma[2] = {1.0F, 1.0F};
    float grad_input[4] = {0};
    float grad_gamma[2] = {0};
    float grad_beta[2] = {0};
    assert_any_status(fb_dnn_batchnorm_backward(1, 2, 1, 2, input, grad_out, gamma, 1e-5F, grad_input, grad_gamma,
                                                grad_beta),
                      "fb_dnn_batchnorm_backward");
}

static void test_fb_dnn_layernorm_forward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float gamma[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float beta_norm[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_layernorm_forward(1, 4, input, gamma, beta_norm, 1e-5F, output), "fb_dnn_layernorm_forward");
}

static void test_fb_dnn_layernorm_backward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float grad_out[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float gamma[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float grad_input[4] = {0};
    float grad_gamma[4] = {0};
    float grad_beta[4] = {0};
    assert_any_status(fb_dnn_layernorm_backward(1, 4, input, grad_out, gamma, 1e-5F, grad_input, grad_gamma, grad_beta),
                      "fb_dnn_layernorm_backward");
}

static void test_fb_dnn_instancenorm_forward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float gamma[2] = {1.0F, 1.0F};
    float beta_norm[2] = {0.0F, 0.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_instancenorm_forward(1, 2, 1, 2, input, gamma, beta_norm, 1e-5F, output),
                      "fb_dnn_instancenorm_forward");
}

static void test_fb_dnn_groupnorm_forward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float gamma[2] = {1.0F, 1.0F};
    float beta_norm[2] = {0.0F, 0.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_groupnorm_forward(1, 2, 1, 2, input, 1, gamma, beta_norm, 1e-5F, output),
                      "fb_dnn_groupnorm_forward");
}

static void test_fb_dnn_dropout_forward(void) {
    float input[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
    float output[8] = {0};
    int mask[8] = {0};
    assert_any_status(fb_dnn_dropout_forward(8, input, output, 0.2F, (uint64_t)1234, mask), "fb_dnn_dropout_forward");
}

static void test_fb_dnn_dropout_backward(void) {
    float grad_out[8] = {1.0F, 1.0F, 1.0F, 1.0F, 1.0F, 1.0F, 1.0F, 1.0F};
    int mask[8] = {1, 0, 1, 0, 1, 0, 1, 0};
    float grad_input[8] = {0};
    assert_any_status(fb_dnn_dropout_backward(8, grad_out, mask, grad_input), "fb_dnn_dropout_backward");
}

static void test_fb_dnn_softmax_forward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_softmax_forward(2, 2, input, output), "fb_dnn_softmax_forward");
}

static void test_fb_dnn_logsoftmax_forward(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_logsoftmax_forward(2, 2, input, output), "fb_dnn_logsoftmax_forward");
}

static void test_fb_dnn_softmax_backward(void) {
    float output[4] = {0.1F, 0.9F, 0.3F, 0.7F};
    float grad_out[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float grad_input[4] = {0};
    assert_any_status(fb_dnn_softmax_backward(2, 2, output, grad_out, grad_input), "fb_dnn_softmax_backward");
}

static void test_fb_dnn_logsoftmax_backward(void) {
    float output[4] = {-1.0F, -0.1F, -1.2F, -0.2F};
    float grad_out[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float grad_input[4] = {0};
    assert_any_status(fb_dnn_logsoftmax_backward(2, 2, output, grad_out, grad_input), "fb_dnn_logsoftmax_backward");
}

static void test_fb_dnn_rnn_forward(void) {
    float input[2] = {1.0F, 2.0F};
    float hidden[2] = {0};
    float weights[64] = {0};
    float output[2] = {0};
    float new_hidden[2] = {0};
    assert_any_status(fb_dnn_rnn_forward(1, 1, 2, 2, input, hidden, weights, output, new_hidden), "fb_dnn_rnn_forward");
}

static void test_fb_dnn_lstm_forward(void) {
    float input[2] = {1.0F, 2.0F};
    float hidden[2] = {0};
    float cell[2] = {0};
    float weights[128] = {0};
    float output[2] = {0};
    float new_hidden[2] = {0};
    float new_cell[2] = {0};
    assert_any_status(fb_dnn_lstm_forward(1, 1, 2, 2, input, hidden, cell, weights, output, new_hidden, new_cell),
                      "fb_dnn_lstm_forward");
}

static void test_fb_dnn_gru_forward(void) {
    float input[2] = {1.0F, 2.0F};
    float hidden[2] = {0};
    float weights[128] = {0};
    float output[2] = {0};
    float new_hidden[2] = {0};
    assert_any_status(fb_dnn_gru_forward(1, 1, 2, 2, input, hidden, weights, output, new_hidden), "fb_dnn_gru_forward");
}

static void test_fb_dnn_rnn_backward_data(void) {
    float grad_out[2] = {1.0F, 1.0F};
    float weights[64] = {0};
    float grad_input[2] = {0};
    float grad_hidden[2] = {0};
    assert_any_status(fb_dnn_rnn_backward_data(1, 1, 2, 2, grad_out, weights, grad_input, grad_hidden),
                      "fb_dnn_rnn_backward_data");
}

static void test_fb_dnn_rnn_backward_weights(void) {
    float input[2] = {1.0F, 2.0F};
    float hidden[2] = {0};
    float grad_out[2] = {1.0F, 1.0F};
    float grad_weights[64] = {0};
    assert_any_status(fb_dnn_rnn_backward_weights(1, 1, 2, 2, input, hidden, grad_out, grad_weights),
                      "fb_dnn_rnn_backward_weights");
}

static void test_fb_dnn_scaled_dot_product_attention(void) {
    float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float k_mat[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float v_mat[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float mask[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_scaled_dot_product_attention(1, 1, 2, 2, q, k_mat, v_mat, mask, 0.0F, output),
                      "fb_dnn_scaled_dot_product_attention");
}

static void test_fb_dnn_multi_head_attention(void) {
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float q_w[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float k_w[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float v_w[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_multi_head_attention(1, 2, 2, 1, input, q_w, k_w, v_w, output),
                      "fb_dnn_multi_head_attention");
}

static void test_fb_dnn_flash_attention_forward(void) {
    float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float k_mat[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float v_mat[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0};
    assert_any_status(fb_dnn_flash_attention_forward(1, 1, 2, 2, q, k_mat, v_mat, output),
                      "fb_dnn_flash_attention_forward");
}

static void test_fb_dnn_flash_attention_backward(void) {
    float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float k_mat[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float v_mat[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0};
    float grad_out[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float grad_q[4] = {0};
    float grad_k[4] = {0};
    float grad_v[4] = {0};
    assert_any_status(fb_dnn_flash_attention_backward(1, 1, 2, 2, q, k_mat, v_mat, output, grad_out, grad_q, grad_k,
                                                      grad_v),
                      "fb_dnn_flash_attention_backward");
}

static void test_fb_dnn_conv_bias_relu(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float bias[1] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv_bias_relu(input, weights, bias, output, &desc), "fb_dnn_conv_bias_relu");
}

static void test_fb_dnn_conv_batchnorm_relu(void) {
    fb_dnn_conv_desc_t desc = make_conv_desc();
    float input[16] = {0};
    float weights[9] = {0};
    float gamma[1] = {1.0F};
    float beta_norm[1] = {0.0F};
    float output[16] = {0};
    assert_any_status(fb_dnn_conv_batchnorm_relu(input, weights, gamma, beta_norm, 1e-5F, output, &desc),
                      "fb_dnn_conv_batchnorm_relu");
}

static void test_fb_dnn_linear_relu(void) {
    float input[2] = {1.0F, 2.0F};
    float weights[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float bias[2] = {0.0F, 0.0F};
    float output[2] = {0};
    assert_any_status(fb_dnn_linear_relu(1, 2, 2, input, weights, bias, output), "fb_dnn_linear_relu");
}

static void test_fb_dnn_linear_gelu(void) {
    float input[2] = {1.0F, 2.0F};
    float weights[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float bias[2] = {0.0F, 0.0F};
    float output[2] = {0};
    assert_any_status(fb_dnn_linear_gelu(1, 2, 2, input, weights, bias, output), "fb_dnn_linear_gelu");
}

static void test_fb_dnn_residual_block(void) {
    float input[16] = {0};
    float weights[9] = {0};
    float output[16] = {0};
    assert_any_status(fb_dnn_residual_block(1, 1, 4, 4, input, weights, output), "fb_dnn_residual_block");
}

int main(void) {
    printf("=== fb_dnn generic ops basic tests ===\n");
    test_fb_dnn_conv2d_forward();
    test_fb_dnn_conv3d_forward();
    test_fb_dnn_conv_grouped();
    test_fb_dnn_conv_depthwise();
    test_fb_dnn_conv_dilated();
    test_fb_dnn_conv_transposed();
    test_fb_dnn_conv_backward_data();
    test_fb_dnn_conv_backward_filter();
    test_fb_dnn_conv_backward_bias();
    test_fb_dnn_conv_find_algorithm();
    test_fb_dnn_maxpool_forward();
    test_fb_dnn_avgpool_forward();
    test_fb_dnn_globalpool();
    test_fb_dnn_adaptivepool();
    test_fb_dnn_maxpool_backward();
    test_fb_dnn_avgpool_backward();
    test_fb_dnn_relu();
    test_fb_dnn_leaky_relu();
    test_fb_dnn_elu();
    test_fb_dnn_gelu();
    test_fb_dnn_swish();
    test_fb_dnn_mish();
    test_fb_dnn_sigmoid();
    test_fb_dnn_tanh();
    test_fb_dnn_softplus();
    test_fb_dnn_relu_backward();
    test_fb_dnn_batchnorm_forward_training();
    test_fb_dnn_batchnorm_forward_inference();
    test_fb_dnn_batchnorm_backward();
    test_fb_dnn_layernorm_forward();
    test_fb_dnn_layernorm_backward();
    test_fb_dnn_instancenorm_forward();
    test_fb_dnn_groupnorm_forward();
    test_fb_dnn_dropout_forward();
    test_fb_dnn_dropout_backward();
    test_fb_dnn_softmax_forward();
    test_fb_dnn_logsoftmax_forward();
    test_fb_dnn_softmax_backward();
    test_fb_dnn_logsoftmax_backward();
    test_fb_dnn_rnn_forward();
    test_fb_dnn_lstm_forward();
    test_fb_dnn_gru_forward();
    test_fb_dnn_rnn_backward_data();
    test_fb_dnn_rnn_backward_weights();
    test_fb_dnn_scaled_dot_product_attention();
    test_fb_dnn_multi_head_attention();
    test_fb_dnn_flash_attention_forward();
    test_fb_dnn_flash_attention_backward();
    test_fb_dnn_conv_bias_relu();
    test_fb_dnn_conv_batchnorm_relu();
    test_fb_dnn_linear_relu();
    test_fb_dnn_linear_gelu();
    test_fb_dnn_residual_block();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
