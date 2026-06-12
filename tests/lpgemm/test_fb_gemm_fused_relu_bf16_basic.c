#include "fb_lpgemm.h"

#define GEMM_BIAS_ACT_BF16_LABEL "fb_gemm_fused_relu_bf16"
#define GEMM_BIAS_ACT_BF16_CALL(M, N, K, ALPHA, A, B, BETA, C, BIAS)                                                   \
    fb_gemm_fused_relu_bf16((M), (N), (K), (ALPHA), (A), (B), (BETA), (C), (BIAS))
#define GEMM_BIAS_ACT_BF16_EXPECT(VALUE) ((VALUE) > 0.0F ? (VALUE) : 0.0F)

#include "gemm_bias_activation_bf16_test_template.h"