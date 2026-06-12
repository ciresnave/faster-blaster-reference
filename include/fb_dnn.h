/**
 * fb_dnn.h — Deep Learning Primitives Reference API (Section 13)
 *
 * Sequential CPU reference for cuDNN / MIOpen / oneDNN operations.
 * Convolution uses direct (O(N²)) algorithm; normalization, pooling and
 * activation functions use straightforward loops — correct but not fast.
 */
#ifndef FB_DNN_H
#define FB_DNN_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Common descriptor types (minimal reference-impl version)
 * ========================================================================= */
typedef struct {
    int batch, channels, height, width; /* NCHW */
    int out_channels, kernel_h, kernel_w;
    int pad_h, pad_w, stride_h, stride_w;
    int dilation_h, dilation_w;
    int groups;
    /* 3-D extension (zero = 2-D mode) */
    int depth, kernel_d, pad_d, stride_d, dilation_d;
} fb_dnn_conv_desc_t;

typedef struct {
    int batch, channels, height, width;
    int kernel_h, kernel_w;
    int pad_h, pad_w, stride_h, stride_w;
} fb_dnn_pool_desc_t;

/* =========================================================================
 * 13.1 Convolution
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_dnn_conv2d_forward(const float *input, const float *weights, float *output,
                                  const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv3d_forward(const float *input, const float *weights, float *output, int N, int C, int D, int H,
                                  int W, int K, int kD, int kH, int kW, int pad, int stride);
FBR_EXPORT fb_status_t fb_dnn_conv_grouped(const float *input, const float *weights, float *output,
                                const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_depthwise(const float *input, const float *weights, float *output,
                                  const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_dilated(const float *input, const float *weights, float *output,
                                const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_transposed(const float *input, const float *weights, float *output,
                                   const fb_dnn_conv_desc_t *desc);

FBR_EXPORT fb_status_t fb_dnn_conv_backward_data(const float *grad_out, const float *weights, float *grad_input,
                                      const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_backward_filter(const float *input, const float *grad_out, float *grad_weights,
                                        const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_backward_bias(const float *grad_out, float *grad_bias, const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_find_algorithm(const fb_dnn_conv_desc_t *desc, int *algorithm_id);

/* =========================================================================
 * 13.2 Pooling
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_dnn_maxpool_forward(const float *input, float *output, int *indices, const fb_dnn_pool_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_avgpool_forward(const float *input, float *output, const fb_dnn_pool_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_globalpool(const float *input, int N, int C, int H, int W, float *output, int mode);
FBR_EXPORT fb_status_t fb_dnn_adaptivepool(const float *input, int N, int C, int H, int W, float *output, int out_H, int out_W);
FBR_EXPORT fb_status_t fb_dnn_maxpool_backward(const float *input, const float *grad_out, const int *indices, float *grad_input,
                                    const fb_dnn_pool_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_avgpool_backward(const float *grad_out, float *grad_input, const fb_dnn_pool_desc_t *desc);

/* =========================================================================
 * 13.3 Activation functions (forward)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_dnn_relu(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_leaky_relu(int n, const float *input, float *output, float negative_slope);
FBR_EXPORT fb_status_t fb_dnn_elu(int n, const float *input, float *output, float alpha);
FBR_EXPORT fb_status_t fb_dnn_gelu(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_swish(int n, const float *input, float *output, float beta);
FBR_EXPORT fb_status_t fb_dnn_mish(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_sigmoid(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_tanh(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_softplus(int n, const float *input, float *output);

FBR_EXPORT fb_status_t fb_dnn_relu_backward(int n, const float *input, const float *grad_out, float *grad_input);

/* Activation backward passes (gradient through activation) — fb_* naming matches fb_dnn.c */
FBR_EXPORT fb_status_t fb_relu_backward     (int n, const float *dy, const float *x, float *dx);
FBR_EXPORT fb_status_t fb_leaky_relu_backward(int n, const float *dy, const float *x, float *dx, float neg_slope);
FBR_EXPORT fb_status_t fb_sigmoid_backward  (int n, const float *dy, const float *y, float *dx);
FBR_EXPORT fb_status_t fb_tanh_backward     (int n, const float *dy, const float *y, float *dx);
FBR_EXPORT fb_status_t fb_elu_backward      (int n, const float *dy, const float *x, float *dx, float alpha);
FBR_EXPORT fb_status_t fb_gelu_backward     (int n, const float *dy, const float *x, float *dx);
FBR_EXPORT fb_status_t fb_swish_backward    (int n, const float *dy, const float *x, float *dx);
FBR_EXPORT fb_status_t fb_mish_backward     (int n, const float *dy, const float *x, float *dx);
FBR_EXPORT fb_status_t fb_softplus_backward (int n, const float *dy, const float *x, float *dx);

/* LSTM / GRU backward (stub — returns NOT_SUPPORTED until forward is implemented) */
FBR_EXPORT fb_status_t fb_gru_forward(
        const float *input, const float *h0,
        const float *weights, const float *bias,
        float *output, float *h_n,
        int seq_len, int batch, int input_size, int hidden_size);
FBR_EXPORT fb_status_t fb_lstm_backward(
        const float *grad_output, const float *grad_h_n, const float *grad_c_n,
        const float *input, const float *h0, const float *c0,
        const float *weights, const float *bias,
        float *grad_input, float *grad_h0, float *grad_c0, float *grad_weights, float *grad_bias,
        int seq_len, int batch, int input_size, int hidden_size);
FBR_EXPORT fb_status_t fb_gru_backward(
        const float *grad_output, const float *grad_h_n,
        const float *input, const float *h0,
        const float *weights, const float *bias,
        float *grad_input, float *grad_h0, float *grad_weights, float *grad_bias,
        int seq_len, int batch, int input_size, int hidden_size);

/* Flash / scaled-dot-product attention backward */
FBR_EXPORT fb_status_t fb_flash_attention_forward(
        const float *Q, const float *K, const float *V,
        float *output, int batch, int heads, int seq_len, int head_dim);
FBR_EXPORT fb_status_t fb_flash_attention_backward(
        const float *Q, const float *K, const float *V,
        const float *output, const float *grad_output,
        float *grad_Q, float *grad_K, float *grad_V,
        int batch, int heads, int seq_len, int head_dim);

/* =========================================================================
 * 13.4 Normalization
 * fb_normalize_unified() is the shared flat-vector convenience entry point;
 * the shaped DNN aliases below expose N/C/H/W and N/D forms directly.
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_normalize_unified(int n, const float *input, float *output, int norm_type, /* fb_norm_type_t */
                                 int mode,                                                /* training=1 / inference=0 */
                                 float eps, const float *gamma, const float *beta_norm, int num_groups);

FBR_EXPORT fb_status_t fb_dnn_batchnorm_forward_training(int N, int C, int H, int W, const float *input, const float *gamma,
                                              const float *beta_norm, float eps, float *output, float *running_mean,
                                              float *running_var);
FBR_EXPORT fb_status_t fb_dnn_batchnorm_forward_inference(int N, int C, int H, int W, const float *input, const float *gamma,
                                               const float *beta_norm, const float *mean, const float *var, float eps,
                                               float *output);
FBR_EXPORT fb_status_t fb_dnn_batchnorm_backward(int N, int C, int H, int W, const float *input, const float *grad_out,
                                      const float *gamma, float eps, float *grad_input, float *grad_gamma,
                                      float *grad_beta);
FBR_EXPORT fb_status_t fb_dnn_layernorm_forward(int N, int D, const float *input, const float *gamma, const float *beta_norm,
                                     float eps, float *output);
FBR_EXPORT fb_status_t fb_dnn_layernorm_backward(int N, int D, const float *input, const float *grad_out, const float *gamma,
                                      float eps, float *grad_input, float *grad_gamma, float *grad_beta);
FBR_EXPORT fb_status_t fb_dnn_instancenorm_forward(int N, int C, int H, int W, const float *input, const float *gamma,
                                        const float *beta_norm, float eps, float *output);
FBR_EXPORT fb_status_t fb_dnn_groupnorm_forward(int N, int C, int H, int W, const float *input, int num_groups, const float *gamma,
                                     const float *beta_norm, float eps, float *output);

/* =========================================================================
 * 13.5 Dropout
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_dnn_dropout_forward(int n, const float *input, float *output, float dropout_rate, uint64_t seed,
                                   int *mask);
FBR_EXPORT fb_status_t fb_dnn_dropout_backward(int n, const float *grad_out, const int *mask, float *grad_input);

/* =========================================================================
 * 13.6 Softmax
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_dnn_softmax_forward(int N, int D, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_logsoftmax_forward(int N, int D, const float *input, float *output);
FBR_EXPORT fb_status_t fb_dnn_softmax_backward(int N, int D, const float *output, const float *grad_out, float *grad_input);
FBR_EXPORT fb_status_t fb_dnn_logsoftmax_backward(int N, int D, const float *output, const float *grad_out, float *grad_input);

/* =========================================================================
 * 13.7 RNN / LSTM / GRU
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_rnn_forward(const float *input, const float *h0, const float *w_ih, const float *w_hh,
                           const float *bias, float *output, float *h_n,
                           int seq_len, int batch, int input_size, int hidden_size);
FBR_EXPORT fb_status_t fb_lstm_forward(const float *input, const float *h0, const float *c0,
                            const float *weights, const float *bias, float *output, float *h_n, float *c_n,
                            int seq_len, int batch, int input_size, int hidden_size);
FBR_EXPORT fb_status_t fb_dnn_rnn_forward(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                               const float *hidden, const float *weights, float *output, float *new_hidden);
FBR_EXPORT fb_status_t fb_dnn_lstm_forward(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                                const float *hidden, const float *cell, const float *weights, float *output,
                                float *new_hidden, float *new_cell);
FBR_EXPORT fb_status_t fb_dnn_gru_forward(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                               const float *hidden, const float *weights, float *output, float *new_hidden);
FBR_EXPORT fb_status_t fb_dnn_rnn_backward_data(int seq_len, int batch, int input_size, int hidden_size, const float *grad_out,
                                     const float *weights, float *grad_input, float *grad_hidden);
FBR_EXPORT fb_status_t fb_dnn_rnn_backward_weights(int seq_len, int batch, int input_size, int hidden_size, const float *input,
                                        const float *hidden, const float *grad_out, float *grad_weights);

/* =========================================================================
 * 13.8 Attention
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_scaled_dot_product_attention(const float *Q, const float *K, const float *V, float *output,
                                             int batch, int heads, int seq_len, int head_dim);
FBR_EXPORT fb_status_t fb_multi_head_attention(const float *Q, const float *K, const float *V,
                                     const float *w_q, const float *w_k, const float *w_v, const float *w_o,
                                     float *output, int batch, int seq_len, int embed_dim, int num_heads);
FBR_EXPORT fb_status_t fb_dnn_scaled_dot_product_attention(int N, int H, int S, int D, const float *Q, const float *K_mat,
                                                const float *V_mat, const float *mask, float dropout, float *output);
FBR_EXPORT fb_status_t fb_dnn_multi_head_attention(int N, int S, int E, int num_heads, const float *input, const float *Q_w,
                                        const float *K_w, const float *V_w, float *output);
FBR_EXPORT fb_status_t fb_dnn_flash_attention_forward(int N, int H, int S, int D, const float *Q, const float *K_mat,
                                           const float *V_mat, float *output);
FBR_EXPORT fb_status_t fb_dnn_flash_attention_backward(int N, int H, int S, int D, const float *Q, const float *K_mat,
                                            const float *V_mat, const float *output, const float *grad_out,
                                            float *grad_Q, float *grad_K, float *grad_V);

/* =========================================================================
 * 13.9 Fused operations
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_fused_conv_bias_relu(
        const float *input, const float *weight, const float *bias,
        float *output, const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_fused_conv_batchnorm_relu(
        const float *input, const float *weight, const float *bias,
        const float *gamma, const float *beta, const float *mean, const float *var,
        float *output, const fb_dnn_conv_desc_t *desc, float eps);
FBR_EXPORT fb_status_t fb_dnn_conv_bias_relu(const float *input, const float *weights, const float *bias, float *output,
                                  const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_conv_batchnorm_relu(const float *input, const float *weights, const float *gamma,
                                       const float *beta_norm, float eps, float *output,
                                       const fb_dnn_conv_desc_t *desc);
FBR_EXPORT fb_status_t fb_dnn_linear_relu(int N, int in_f, int out_f, const float *input, const float *weights, const float *bias,
                               float *output);
FBR_EXPORT fb_status_t fb_dnn_linear_gelu(int N, int in_f, int out_f, const float *input, const float *weights, const float *bias,
                               float *output);
FBR_EXPORT fb_status_t fb_dnn_residual_block(int N, int C, int H, int W, const float *input, const float *weights, float *output);

#ifdef __cplusplus
}
#endif

#endif /* FB_DNN_H */
