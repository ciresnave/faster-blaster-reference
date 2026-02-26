/*
 * test_fb_dnn_basic.c — Deep Learning Primitives (Section 13)
 *
 * Covers activations, pooling, normalization, softmax, and a simple
 * 1×1 convolution.  All expected values are computed analytically so
 * the tests are self-contained.
 */
/*
 * NOTE: fb_dnn.h declares fb_dnn_* wrapper names that are not yet
 * implemented as symbols.  We include it for struct definitions only
 * and forward-declare the actual fb_dnn.c function names directly.
 */
#include "fb_dnn.h"       /* fb_dnn_conv_desc_t, fb_dnn_pool_desc_t, fb_status_t */
#include "test_common.h"
#include "complex_math_builtins.h"
#include <string.h>

/* -------------------------------------------------------------------------
 * Forward declarations — actual symbol names implemented in fb_dnn.c
 * ------------------------------------------------------------------------- */
fb_status_t fb_relu_forward(int n, const float *x, float *y);
fb_status_t fb_leaky_relu_forward(int n, const float *x, float *y, float neg_slope);
fb_status_t fb_sigmoid_forward(int n, const float *x, float *y);
fb_status_t fb_gelu_forward(int n, const float *x, float *y);
fb_status_t fb_tanh_forward(int n, const float *x, float *y);
fb_status_t fb_relu_backward(int n, const float *dy, const float *x, float *dx);
fb_status_t fb_softmax_forward(const float *input, float *output,
                                int batch, int n_classes);
fb_status_t fb_log_softmax_forward(const float *input, float *output,
                                    int batch, int n_classes);
fb_status_t fb_avgpool2d_forward(const float *input, float *output,
                                  const fb_dnn_pool_desc_t *d);
fb_status_t fb_globalavgpool2d_forward(const float *input, float *output,
                                        int batch, int channels,
                                        int height, int width);
fb_status_t fb_layer_norm_forward(const float *input, const float *gamma,
                                   const float *beta, float *output,
                                   int n_outer, int n_inner, float eps);
fb_status_t fb_conv2d_forward(const float *input, const float *weight,
                               const float *bias, float *output,
                               const fb_dnn_conv_desc_t *d);
fb_status_t fb_fused_linear_relu(const float *input, const float *weight,
                                  const float *bias, float *output,
                                  int batch, int in_features, int out_features);
fb_status_t fb_dropout_forward(const float *input, float *output, int n,
                                float p, const float *mask);

/* -------------------------------------------------------------------------
 * 13.3 Activation functions
 * ------------------------------------------------------------------------- */

static void test_relu(void) {
    float in[4]  = { -2.0f, -0.5f, 0.0f, 3.0f };
    float out[4] = { 0 };
    fb_status_t st = fb_relu_forward(4, in, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "relu status");
    ASSERT_EQ_FLT(out[0], 0.0f,  1e-6f, "relu(-2)  = 0");
    ASSERT_EQ_FLT(out[1], 0.0f,  1e-6f, "relu(-0.5)= 0");
    ASSERT_EQ_FLT(out[2], 0.0f,  1e-6f, "relu(0)   = 0");
    ASSERT_EQ_FLT(out[3], 3.0f,  1e-6f, "relu(3)   = 3");
}

static void test_leaky_relu(void) {
    float in[3]  = { -1.0f, 0.0f, 2.0f };
    float out[3] = { 0 };
    fb_status_t st = fb_leaky_relu_forward(3, in, out, 0.1f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "leaky_relu status");
    ASSERT_EQ_FLT(out[0], -0.1f, 1e-6f, "leaky_relu(-1, 0.1) = -0.1");
    ASSERT_EQ_FLT(out[2],  2.0f, 1e-6f, "leaky_relu(2,  0.1) =  2.0");
}

static void test_sigmoid(void) {
    float in[3]  = { 0.0f, 100.0f, -100.0f };
    float out[3] = { 0 };
    fb_status_t st = fb_sigmoid_forward(3, in, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sigmoid status");
    ASSERT_EQ_FLT(out[0], 0.5f, 1e-5f, "sigmoid(0)     = 0.5");
    ASSERT_EQ_FLT(out[1], 1.0f, 1e-5f, "sigmoid(+inf) ~= 1.0");
    ASSERT_EQ_FLT(out[2], 0.0f, 1e-5f, "sigmoid(-inf) ~= 0.0");
}

static void test_gelu(void) {
    float in[2]  = { 0.0f, 1.0f };
    float out[2] = { 0 };
    fb_status_t st = fb_gelu_forward(2, in, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gelu status");
    /* gelu(0) = 0 */
    ASSERT_EQ_FLT(out[0], 0.0f,  1e-5f, "gelu(0) = 0");
    /* gelu(1) ≈ 0.8413  (exact: x * Phi(x), Phi(1)≈0.8413) */
    ASSERT_TRUE(out[1] > 0.5f, "gelu(1) > 0.5");
}

static void test_tanh_act(void) {
    float in[3]  = { 0.0f, 1.0f, -1.0f };
    float out[3] = { 0 };
    fb_status_t st = fb_tanh_forward(3, in, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "tanh status");
    ASSERT_EQ_FLT(out[0],  0.0f,         1e-5f, "tanh(0)  = 0");
    ASSERT_EQ_FLT(out[1],  tanhf(1.0f),  1e-5f, "tanh(1)");
    ASSERT_EQ_FLT(out[2],  tanhf(-1.0f), 1e-5f, "tanh(-1)");
}

static void test_relu_backward(void) {
    /* Only positive inputs pass gradient through */
    float input[4]    = { -1.0f, 0.5f, -0.1f, 2.0f };
    float grad_out[4] = {  1.0f, 1.0f,  1.0f, 1.0f };
    float grad_in[4]  = { 0 };
    /* fb_relu_backward(n, dy, x, dx) — dy=grad_out, x=input */
    fb_status_t st = fb_relu_backward(4, grad_out, input, grad_in);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "relu_backward status");
    ASSERT_EQ_FLT(grad_in[0], 0.0f, 1e-6f, "relu_bwd(-1) = 0");
    ASSERT_EQ_FLT(grad_in[1], 1.0f, 1e-6f, "relu_bwd(0.5)= 1");
    ASSERT_EQ_FLT(grad_in[3], 1.0f, 1e-6f, "relu_bwd(2)  = 1");
}

/* -------------------------------------------------------------------------
 * 13.6 Softmax
 * ------------------------------------------------------------------------- */

static void test_softmax(void) {
    /* 1 row, 3 classes: [1, 2, 3] */
    float in[3]  = { 1.0f, 2.0f, 3.0f };
    float out[3] = { 0 };
    /* signature: (input, output, batch, n_classes) */
    fb_status_t st = fb_softmax_forward(in, out, 1, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "softmax status");
    /* Values must be positive and sum to 1 */
    float s = out[0] + out[1] + out[2];
    ASSERT_EQ_FLT(s, 1.0f, 1e-5f, "softmax sums to 1");
    ASSERT_TRUE(out[0] > 0.0f && out[0] < 1.0f, "softmax[0] in (0,1)");
    ASSERT_TRUE(out[2] > out[1] && out[1] > out[0], "softmax monotone");
}

static void test_logsoftmax(void) {
    float in[3]  = { 1.0f, 2.0f, 3.0f };
    float out[3] = { 0 };
    /* signature: (input, output, batch, n_classes) */
    fb_status_t st = fb_log_softmax_forward(in, out, 1, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "logsoftmax status");
    /* All values must be negative (log of probability < 1) */
    ASSERT_TRUE(out[0] < 0.0f, "logsoftmax[0] < 0");
    ASSERT_TRUE(out[1] < 0.0f, "logsoftmax[1] < 0");
    ASSERT_TRUE(out[2] < 0.0f, "logsoftmax[2] < 0");
    /* Argmax preserved */
    ASSERT_TRUE(out[2] > out[1] && out[1] > out[0], "logsoftmax monotone");
}

/* -------------------------------------------------------------------------
 * 13.2 Pooling
 * ------------------------------------------------------------------------- */

static void test_avgpool(void) {
    /* 1 batch, 1 channel, 2×2 image → 1×1 output with 2×2 kernel */
    float in[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    float out[1] = { 0 };
    fb_dnn_pool_desc_t d = {
        .batch    = 1, .channels = 1, .height = 2, .width = 2,
        .kernel_h = 2, .kernel_w = 2,
        .pad_h    = 0, .pad_w = 0,
        .stride_h = 2, .stride_w = 2
    };
    fb_status_t st = fb_avgpool2d_forward(in, out, &d);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "avgpool status");
    ASSERT_EQ_FLT(out[0], 2.5f, 1e-5f, "avgpool(1,2,3,4) = 2.5");
}

static void test_globalpool(void) {
    /* 1 batch, 2 channels, 2×2 → 1×1 per channel */
    float in[8] = { 1.0f, 2.0f, 3.0f, 4.0f,   /* ch0 */
                    5.0f, 6.0f, 7.0f, 8.0f };  /* ch1 */
    float out[2] = { 0 };
    /* signature: (input, output, batch, channels, height, width) */
    fb_status_t st = fb_globalavgpool2d_forward(in, out, 1, 2, 2, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "globalpool status");
    ASSERT_EQ_FLT(out[0], 2.5f, 1e-5f, "globalavgpool ch0 = 2.5");
    ASSERT_EQ_FLT(out[1], 6.5f, 1e-5f, "globalavgpool ch1 = 6.5");
}

/* -------------------------------------------------------------------------
 * 13.4 Normalisation — LayerNorm
 * ------------------------------------------------------------------------- */

static void test_layernorm(void) {
    /* 1 sample, D=4, zero-mean data → output should be normalised */
    float in[4]    = { 1.0f, 2.0f, 3.0f, 4.0f };
    float gamma[4] = { 1.0f, 1.0f, 1.0f, 1.0f };
    float beta[4]  = { 0.0f, 0.0f, 0.0f, 0.0f };
    float out[4]   = { 0 };
    /* signature: (input, gamma, beta, output, n_outer, n_inner, eps) */
    fb_status_t st = fb_layer_norm_forward(in, gamma, beta, out, 1, 4, 1e-5f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "layernorm status");
    /* Mean of output should be ~0, variance ~1 */
    float mean = (out[0] + out[1] + out[2] + out[3]) * 0.25f;
    ASSERT_EQ_FLT(mean, 0.0f, 1e-4f, "layernorm output mean ≈ 0");
    float var = 0.0f;
    for (int i = 0; i < 4; i++) var += (out[i] - mean) * (out[i] - mean);
    var /= 4.0f;
    ASSERT_EQ_FLT(var, 1.0f, 1e-3f, "layernorm output variance ≈ 1");
}

/* -------------------------------------------------------------------------
 * 13.1 Convolution — 1×1 identity filter
 * ------------------------------------------------------------------------- */

static void test_conv2d_identity(void) {
    /* 1 batch, 1 in-channel, 3×3 image, 1 out-channel, 1×1 kernel, weight=1 */
    float input[9]   = { 1,2,3,4,5,6,7,8,9 };
    float weight[1]  = { 1.0f };       /* 1×1 filter, value=1 */
    float output[9]  = { 0 };
    fb_dnn_conv_desc_t d = {
        .batch = 1, .channels = 1, .height = 3, .width = 3,
        .out_channels = 1, .kernel_h = 1, .kernel_w = 1,
        .pad_h = 0, .pad_w = 0, .stride_h = 1, .stride_w = 1,
        .dilation_h = 1, .dilation_w = 1, .groups = 1
    };
    /* signature: (input, weight, bias, output, desc) — bias=NULL for no bias */
    fb_status_t st = fb_conv2d_forward(input, weight, NULL, output, &d);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "conv2d status");
    for (int i = 0; i < 9; i++) {
        ASSERT_EQ_FLT(output[i], input[i], 1e-5f, "conv2d 1x1 identity pixel");
    }
}

/* -------------------------------------------------------------------------
 * 13.9 Fused operations
 * ------------------------------------------------------------------------- */

static void test_linear_relu(void) {
    /* N=2, in_f=2, out_f=2
     * weights = [[1,0],[0,1]]  (identity)
     * bias    = [0, 0]
     * input   = [[-1, 2], [3, -4]]
     * expected linear output before relu: [[-1,2],[3,-4]]
     * after relu: [[0,2],[3,0]]
     */
    float input[4]   = { -1.0f, 2.0f, 3.0f, -4.0f };
    float weights[4] = {  1.0f, 0.0f, 0.0f,  1.0f };
    float bias[2]    = {  0.0f, 0.0f };
    float output[4]  = { 0 };
    /* signature: (input, weight, bias, output, batch, in_features, out_features) */
    fb_status_t st = fb_fused_linear_relu(input, weights, bias, output, 2, 2, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "linear_relu status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-5f, "linear_relu [0] = 0");
    ASSERT_EQ_FLT(output[1], 2.0f, 1e-5f, "linear_relu [1] = 2");
    ASSERT_EQ_FLT(output[2], 3.0f, 1e-5f, "linear_relu [2] = 3");
    ASSERT_EQ_FLT(output[3], 0.0f, 1e-5f, "linear_relu [3] = 0");
}

/* -------------------------------------------------------------------------
 * 13.5 Dropout (training, rate=0 → passthrough)
 * ------------------------------------------------------------------------- */

static void test_dropout_zero_rate(void) {
    float in[4]   = { 1.0f, 2.0f, 3.0f, 4.0f };
    float out[4]  = { 0 };
    /* signature: (input, output, n, p, mask) — mask=NULL → all kept */
    fb_status_t st = fb_dropout_forward(in, out, 4, 0.0f, NULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "dropout(0) status");
    /* At rate=0 nothing is dropped — output equals input */
    for (int i = 0; i < 4; i++) {
        ASSERT_EQ_FLT(out[i], in[i], 1e-5f, "dropout(0) passthrough");
    }
}

/* =========================================================================
 * main
 * ========================================================================= */

int main(void) {
    printf("=== fb_dnn tests (Section 13) ===\n");

    test_relu();
    test_leaky_relu();
    test_sigmoid();
    test_gelu();
    test_tanh_act();
    test_relu_backward();
    test_softmax();
    test_logsoftmax();
    test_avgpool();
    test_globalpool();
    test_layernorm();
    test_conv2d_identity();
    test_linear_relu();
    test_dropout_zero_rate();

    printf("Results: %d/%d passed\n",
           global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
