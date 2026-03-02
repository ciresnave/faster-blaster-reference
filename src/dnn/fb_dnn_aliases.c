#include "fb_dnn.h"

#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>

FBR_EXPORT fb_status_t fb_conv2d_forward(const float *input, const float *weight, const float *bias, float *output,
                              const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv3d_forward(const float *input, const float *weight, const float *bias, float *output,
                              const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_grouped_forward(const float *input, const float *weight, const float *bias, float *output,
                                      const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_depthwise_forward(const float *input, const float *weight, const float *bias, float *output,
                                        const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_dilated_forward(const float *input, const float *weight, const float *bias, float *output,
                                      const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_transposed_forward(const float *input, const float *weight, const float *bias, float *output,
                                         const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_backward_data(const float *g, const float *w, float *di, const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_backward_weight(const float *g, const float *x, float *dw, const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_conv2d_backward_bias(const float *g, float *db, int k);

FBR_EXPORT fb_status_t fb_maxpool2d_forward(const float *input, float *output, const fb_dnn_pool_desc_t *d);
FBR_EXPORT fb_status_t fb_avgpool2d_forward(const float *input, float *output, const fb_dnn_pool_desc_t *d);
FBR_EXPORT fb_status_t fb_globalavgpool2d_forward(const float *input, float *output, int batch, int channels, int height,
                                       int width);
FBR_EXPORT fb_status_t fb_adaptiveavgpool2d_forward(const float *input, float *output, int batch, int channels, int in_h,
                                         int in_w, int out_h, int out_w);

FBR_EXPORT fb_status_t fb_relu_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_leaky_relu_forward(int n, const float *x, float *y, float neg_slope);
FBR_EXPORT fb_status_t fb_elu_forward(int n, const float *x, float *y, float alpha);
FBR_EXPORT fb_status_t fb_gelu_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_swish_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_mish_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_sigmoid_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_tanh_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_softplus_forward(int n, const float *x, float *y);
FBR_EXPORT fb_status_t fb_relu_backward(int n, const float *dy, const float *x, float *dx);

FBR_EXPORT fb_status_t fb_batch_norm_forward(const float *input, const float *gamma, const float *beta, const float *running_mean,
                                  const float *running_var, float *output, int batch, int channels, int hw,
                                  float eps);
FBR_EXPORT fb_status_t fb_layer_norm_forward(const float *input, const float *gamma, const float *beta, float *output,
                                  int n_outer, int n_inner, float eps);
FBR_EXPORT fb_status_t fb_instance_norm_forward(const float *input, const float *gamma, const float *beta, float *output,
                                     int batch, int channels, int hw, float eps);
FBR_EXPORT fb_status_t fb_group_norm_forward(const float *input, const float *gamma, const float *beta, float *output,
                                  int batch, int channels, int hw, int groups, float eps);

FBR_EXPORT fb_status_t fb_dropout_forward(const float *input, float *output, int n, float p, const float *mask);
FBR_EXPORT fb_status_t fb_softmax_forward(const float *input, float *output, int batch, int n_classes);
FBR_EXPORT fb_status_t fb_log_softmax_forward(const float *input, float *output, int batch, int n_classes);

FBR_EXPORT fb_status_t fb_rnn_forward(const float *input, const float *h0, const float *w_ih, const float *w_hh,
                           const float *bias, float *output, float *h_n, int seq_len, int batch, int input_size,
                           int hidden_size);
FBR_EXPORT fb_status_t fb_lstm_forward(const float *input, const float *h0, const float *c0, const float *weights,
                            const float *bias, float *output, float *h_n, float *c_n, int seq_len, int batch,
                            int input_size, int hidden_size);
FBR_EXPORT fb_status_t fb_gru_forward(const float *input, const float *h0, const float *weights, const float *bias,
                           float *output, float *h_n, int seq_len, int batch, int input_size, int hidden_size);

FBR_EXPORT fb_status_t fb_scaled_dot_product_attention(const float *Q, const float *K, const float *V, float *output, int batch,
                                            int heads, int seq_len, int head_dim);
FBR_EXPORT fb_status_t fb_multi_head_attention(const float *Q, const float *K, const float *V, const float *w_q,
                                    const float *w_k, const float *w_v, const float *w_o, float *output, int batch,
                                    int seq_len, int embed_dim, int num_heads);
FBR_EXPORT fb_status_t fb_flash_attention_forward(const float *Q, const float *K, const float *V, float *output, int batch,
                                       int heads, int seq_len, int head_dim);

FBR_EXPORT fb_status_t fb_fused_conv_bias_relu(const float *input, const float *weight, const float *bias, float *output,
                                    const fb_dnn_conv_desc_t *d);
FBR_EXPORT fb_status_t fb_fused_conv_batchnorm_relu(const float *input, const float *weight, const float *bias,
                                         const float *gamma, const float *beta, const float *mean, const float *var,
                                         float *output, const fb_dnn_conv_desc_t *d, float eps);
FBR_EXPORT fb_status_t fb_fused_linear_relu(const float *input, const float *weight, const float *bias, float *output,
                                 int batch, int in_features, int out_features);
FBR_EXPORT fb_status_t fb_fused_linear_gelu(const float *input, const float *weight, const float *bias, float *output,
                                 int batch, int in_features, int out_features);
FBR_EXPORT fb_status_t fb_fused_residual_block(const float *input, const float *weight1, const float *weight2, float *output,
                                    const fb_dnn_conv_desc_t *d);

static fb_status_t fb_dnn_not_supported(void) {
    return FB_STATUS_NOT_SUPPORTED;
}

FBR_EXPORT fb_status_t fb_dnn_conv2d_forward(const float *input, const float *weights, float *output,
                                  const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_forward(input, weights, NULL, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv3d_forward(const float *input, const float *weights, float *output, int N, int C, int D, int H,
                                  int W, int K, int kD, int kH, int kW, int pad, int stride) {
    (void)D;
    (void)kD;
    fb_dnn_conv_desc_t desc = {0};
    desc.batch = N;
    desc.channels = C;
    desc.height = H;
    desc.width = W;
    desc.out_channels = K;
    desc.kernel_h = kH;
    desc.kernel_w = kW;
    desc.pad_h = pad;
    desc.pad_w = pad;
    desc.stride_h = stride;
    desc.stride_w = stride;
    desc.dilation_h = 1;
    desc.dilation_w = 1;
    desc.groups = 1;
    return fb_conv3d_forward(input, weights, NULL, output, &desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_grouped(const float *input, const float *weights, float *output,
                                const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_grouped_forward(input, weights, NULL, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_depthwise(const float *input, const float *weights, float *output,
                                  const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_depthwise_forward(input, weights, NULL, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_dilated(const float *input, const float *weights, float *output,
                                const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_dilated_forward(input, weights, NULL, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_transposed(const float *input, const float *weights, float *output,
                                   const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_transposed_forward(input, weights, NULL, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_backward_data(const float *grad_out, const float *weights, float *grad_input,
                                      const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_backward_data(grad_out, weights, grad_input, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_backward_filter(const float *input, const float *grad_out, float *grad_weights,
                                        const fb_dnn_conv_desc_t *desc) {
    return fb_conv2d_backward_weight(grad_out, input, grad_weights, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_backward_bias(const float *grad_out, float *grad_bias, const fb_dnn_conv_desc_t *desc) {
    if (!desc) {
        return FB_STATUS_INVALID_ARG;
    }
    return fb_conv2d_backward_bias(grad_out, grad_bias, desc->out_channels);
}

FBR_EXPORT fb_status_t fb_dnn_conv_find_algorithm(const fb_dnn_conv_desc_t *desc, int *algorithm_id) {
    if (!desc || !algorithm_id) {
        return FB_STATUS_INVALID_ARG;
    }
    *algorithm_id = 0;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_dnn_maxpool_forward(const float *input, float *output, int *indices, const fb_dnn_pool_desc_t *desc) {
    (void)indices;
    return fb_maxpool2d_forward(input, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_avgpool_forward(const float *input, float *output, const fb_dnn_pool_desc_t *desc) {
    return fb_avgpool2d_forward(input, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_globalpool(const float *input, int N, int C, int H, int W, float *output, int mode) {
    (void)mode;
    return fb_globalavgpool2d_forward(input, output, N, C, H, W);
}

FBR_EXPORT fb_status_t fb_dnn_adaptivepool(const float *input, int N, int C, int H, int W, float *output, int out_H, int out_W) {
    return fb_adaptiveavgpool2d_forward(input, output, N, C, H, W, out_H, out_W);
}

FBR_EXPORT fb_status_t fb_dnn_maxpool_backward(const float *input, const float *grad_out, const int *indices, float *grad_input,
                                    const fb_dnn_pool_desc_t *desc) {
    (void)input;
    (void)grad_out;
    (void)indices;
    (void)grad_input;
    (void)desc;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_avgpool_backward(const float *grad_out, float *grad_input, const fb_dnn_pool_desc_t *desc) {
    (void)grad_out;
    (void)grad_input;
    (void)desc;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_relu(int n, const float *input, float *output) {
    return fb_relu_forward(n, input, output);
}

FBR_EXPORT fb_status_t fb_dnn_leaky_relu(int n, const float *input, float *output, float negative_slope) {
    return fb_leaky_relu_forward(n, input, output, negative_slope);
}

FBR_EXPORT fb_status_t fb_dnn_elu(int n, const float *input, float *output, float alpha) {
    return fb_elu_forward(n, input, output, alpha);
}

FBR_EXPORT fb_status_t fb_dnn_gelu(int n, const float *input, float *output) {
    return fb_gelu_forward(n, input, output);
}

FBR_EXPORT fb_status_t fb_dnn_swish(int n, const float *input, float *output, float beta) {
    if (!input || !output || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    if (beta == 1.0f) {
        return fb_swish_forward(n, input, output);
    }
    for (int i = 0; i < n; ++i) {
        float x = input[i];
        output[i] = x / (1.0f + expf(-beta * x));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_dnn_mish(int n, const float *input, float *output) {
    return fb_mish_forward(n, input, output);
}

FBR_EXPORT fb_status_t fb_dnn_sigmoid(int n, const float *input, float *output) {
    return fb_sigmoid_forward(n, input, output);
}

FBR_EXPORT fb_status_t fb_dnn_tanh(int n, const float *input, float *output) {
    return fb_tanh_forward(n, input, output);
}

FBR_EXPORT fb_status_t fb_dnn_softplus(int n, const float *input, float *output) {
    return fb_softplus_forward(n, input, output);
}

FBR_EXPORT fb_status_t fb_dnn_relu_backward(int n, const float *input, const float *grad_out, float *grad_input) {
    return fb_relu_backward(n, grad_out, input, grad_input);
}

FBR_EXPORT fb_status_t fb_dnn_batchnorm_forward_training(int N, int C, int H, int W, const float *input, const float *gamma,
                                              const float *beta_norm, float eps, float *output, float *running_mean,
                                              float *running_var) {
    if (!input || !output || N <= 0 || C <= 0 || H <= 0 || W <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    int hw = H * W;
    if (running_mean && running_var) {
        for (int c = 0; c < C; ++c) {
            double mean = 0.0;
            double var = 0.0;
            int count = N * hw;
            for (int n = 0; n < N; ++n) {
                const float *ptr = input + (n * C + c) * hw;
                for (int i = 0; i < hw; ++i) {
                    mean += ptr[i];
                }
            }
            mean /= (double)count;
            for (int n = 0; n < N; ++n) {
                const float *ptr = input + (n * C + c) * hw;
                for (int i = 0; i < hw; ++i) {
                    double d = ptr[i] - mean;
                    var += d * d;
                }
            }
            var /= (double)count;
            running_mean[c] = (float)mean;
            running_var[c] = (float)var;
        }
    }

    return fb_batch_norm_forward(input, gamma, beta_norm, running_mean, running_var, output, N, C, hw, eps);
}

FBR_EXPORT fb_status_t fb_dnn_batchnorm_forward_inference(int N, int C, int H, int W, const float *input, const float *gamma,
                                               const float *beta_norm, const float *mean, const float *var, float eps,
                                               float *output) {
    return fb_batch_norm_forward(input, gamma, beta_norm, mean, var, output, N, C, H * W, eps);
}

FBR_EXPORT fb_status_t fb_dnn_batchnorm_backward(int N, int C, int H, int W, const float *input, const float *grad_out,
                                      const float *gamma, float eps, float *grad_input, float *grad_gamma,
                                      float *grad_beta) {
    (void)N;
    (void)C;
    (void)H;
    (void)W;
    (void)input;
    (void)grad_out;
    (void)gamma;
    (void)eps;
    (void)grad_input;
    (void)grad_gamma;
    (void)grad_beta;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_layernorm_forward(int N, int D, const float *input, const float *gamma, const float *beta_norm,
                                     float eps, float *output) {
    return fb_layer_norm_forward(input, gamma, beta_norm, output, N, D, eps);
}

FBR_EXPORT fb_status_t fb_dnn_layernorm_backward(int N, int D, const float *input, const float *grad_out, const float *gamma,
                                      float eps, float *grad_input, float *grad_gamma, float *grad_beta) {
    (void)N;
    (void)D;
    (void)input;
    (void)grad_out;
    (void)gamma;
    (void)eps;
    (void)grad_input;
    (void)grad_gamma;
    (void)grad_beta;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_instancenorm_forward(int N, int C, int H, int W, const float *input, const float *gamma,
                                        const float *beta_norm, float eps, float *output) {
    return fb_instance_norm_forward(input, gamma, beta_norm, output, N, C, H * W, eps);
}

FBR_EXPORT fb_status_t fb_dnn_groupnorm_forward(int N, int C, int H, int W, const float *input, int num_groups,
                                     const float *gamma, const float *beta_norm, float eps, float *output) {
    return fb_group_norm_forward(input, gamma, beta_norm, output, N, C, H * W, num_groups, eps);
}

FBR_EXPORT fb_status_t fb_dnn_dropout_forward(int n, const float *input, float *output, float dropout_rate, uint64_t seed,
                                   int *mask) {
    if (!input || !output || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    if (!mask) {
        return fb_dropout_forward(input, output, n, dropout_rate, NULL);
    }

    float *mask_f = (float *)malloc((size_t)n * sizeof(float));
    if (!mask_f) {
        return FB_STATUS_ALLOC_FAILED;
    }

    uint64_t state = seed ? seed : 1U;
    for (int i = 0; i < n; ++i) {
        state = state * 6364136223846793005ULL + 1ULL;
        double u = (double)(state >> 11) / (double)(1ULL << 53);
        mask[i] = (u >= (double)dropout_rate) ? 1 : 0;
        mask_f[i] = (float)mask[i];
    }

    fb_status_t status = fb_dropout_forward(input, output, n, dropout_rate, mask_f);
    free(mask_f);
    return status;
}

FBR_EXPORT fb_status_t fb_dnn_dropout_backward(int n, const float *grad_out, const int *mask, float *grad_input) {
    if (!grad_out || !mask || !grad_input || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int i = 0; i < n; ++i) {
        grad_input[i] = mask[i] ? grad_out[i] : 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_dnn_softmax_forward(int N, int D, const float *input, float *output) {
    return fb_softmax_forward(input, output, N, D);
}

FBR_EXPORT fb_status_t fb_dnn_logsoftmax_forward(int N, int D, const float *input, float *output) {
    return fb_log_softmax_forward(input, output, N, D);
}

FBR_EXPORT fb_status_t fb_dnn_softmax_backward(int N, int D, const float *output, const float *grad_out, float *grad_input) {
    (void)N;
    (void)D;
    (void)output;
    (void)grad_out;
    (void)grad_input;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_logsoftmax_backward(int N, int D, const float *output, const float *grad_out, float *grad_input) {
    (void)N;
    (void)D;
    (void)output;
    (void)grad_out;
    (void)grad_input;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_rnn_forward(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                               const float *hidden, const float *weights, float *output, float *new_hidden) {
    if (!weights) {
        return FB_STATUS_INVALID_ARG;
    }
    const float *w_ih = weights;
    const float *w_hh = weights + (size_t)hidden_size * input_size;
    const float *bias = weights + (size_t)hidden_size * input_size + (size_t)hidden_size * hidden_size;
    return fb_rnn_forward(input, hidden, w_ih, w_hh, bias, output, new_hidden, seq_len, batch, input_size,
                          hidden_size);
}

FBR_EXPORT fb_status_t fb_dnn_lstm_forward(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                                const float *hidden, const float *cell, const float *weights, float *output,
                                float *new_hidden, float *new_cell) {
    return fb_lstm_forward(input, hidden, cell, weights, NULL, output, new_hidden, new_cell, seq_len, batch,
                           input_size, hidden_size);
}

FBR_EXPORT fb_status_t fb_dnn_gru_forward(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                               const float *hidden, const float *weights, float *output, float *new_hidden) {
    return fb_gru_forward(input, hidden, weights, NULL, output, new_hidden, seq_len, batch, input_size, hidden_size);
}

FBR_EXPORT fb_status_t fb_dnn_rnn_backward_data(int seq_len, int batch, int input_size, int hidden_size, const float *grad_out,
                                     const float *weights, float *grad_input, float *grad_hidden) {
    (void)seq_len;
    (void)batch;
    (void)input_size;
    (void)hidden_size;
    (void)grad_out;
    (void)weights;
    (void)grad_input;
    (void)grad_hidden;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_rnn_backward_weights(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                                        const float *hidden, const float *grad_out, float *grad_weights) {
    (void)seq_len;
    (void)batch;
    (void)input_size;
    (void)hidden_size;
    (void)input;
    (void)hidden;
    (void)grad_out;
    (void)grad_weights;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_scaled_dot_product_attention(int N, int H, int S, int D, const float *Q, const float *K_mat,
                                                const float *V_mat, const float *mask, float dropout, float *output) {
    (void)mask;
    (void)dropout;
    return fb_scaled_dot_product_attention(Q, K_mat, V_mat, output, N, H, S, D);
}

FBR_EXPORT fb_status_t fb_dnn_multi_head_attention(int N, int S, int E, int num_heads, const float *input, const float *Q_w,
                                        const float *K_w, const float *V_w, float *output) {
    return fb_multi_head_attention(input, input, input, Q_w, K_w, V_w, NULL, output, N, S, E, num_heads);
}

FBR_EXPORT fb_status_t fb_dnn_flash_attention_forward(int N, int H, int S, int D, const float *Q, const float *K_mat,
                                           const float *V_mat, float *output) {
    return fb_flash_attention_forward(Q, K_mat, V_mat, output, N, H, S, D);
}

FBR_EXPORT fb_status_t fb_dnn_flash_attention_backward(int N, int H, int S, int D, const float *Q, const float *K_mat,
                                            const float *V_mat, const float *output, const float *grad_out,
                                            float *grad_Q, float *grad_K, float *grad_V) {
    (void)N;
    (void)H;
    (void)S;
    (void)D;
    (void)Q;
    (void)K_mat;
    (void)V_mat;
    (void)output;
    (void)grad_out;
    (void)grad_Q;
    (void)grad_K;
    (void)grad_V;
    return fb_dnn_not_supported();
}

FBR_EXPORT fb_status_t fb_dnn_conv_bias_relu(const float *input, const float *weights, const float *bias, float *output,
                                  const fb_dnn_conv_desc_t *desc) {
    return fb_fused_conv_bias_relu(input, weights, bias, output, desc);
}

FBR_EXPORT fb_status_t fb_dnn_conv_batchnorm_relu(const float *input, const float *weights, const float *gamma,
                                       const float *beta_norm, float eps, float *output,
                                       const fb_dnn_conv_desc_t *desc) {
    return fb_fused_conv_batchnorm_relu(input, weights, NULL, gamma, beta_norm, NULL, NULL, output, desc, eps);
}

FBR_EXPORT fb_status_t fb_dnn_linear_relu(int N, int in_f, int out_f, const float *input, const float *weights, const float *bias,
                               float *output) {
    return fb_fused_linear_relu(input, weights, bias, output, N, in_f, out_f);
}

FBR_EXPORT fb_status_t fb_dnn_linear_gelu(int N, int in_f, int out_f, const float *input, const float *weights, const float *bias,
                               float *output) {
    return fb_fused_linear_gelu(input, weights, bias, output, N, in_f, out_f);
}

FBR_EXPORT fb_status_t fb_dnn_residual_block(int N, int C, int H, int W, const float *input, const float *weights, float *output) {
    fb_dnn_conv_desc_t desc = {0};
    desc.batch = N;
    desc.channels = C;
    desc.height = H;
    desc.width = W;
    desc.out_channels = C;
    desc.kernel_h = 3;
    desc.kernel_w = 3;
    desc.pad_h = 1;
    desc.pad_w = 1;
    desc.stride_h = 1;
    desc.stride_w = 1;
    desc.dilation_h = 1;
    desc.dilation_w = 1;
    desc.groups = 1;
    return fb_fused_residual_block(input, weights, weights, output, &desc);
}
