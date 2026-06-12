#include "fb_lpgemm.h"

#define GEMM_BIAS_ACT_FP32_LABEL "fb_gemm_fused_relu"
#define GEMM_BIAS_ACT_FP32_CALL(M, N, K, ALPHA, A, B, BETA, C, BIAS)                                                   \
    fb_gemm_fused_relu((M), (N), (K), (ALPHA), (A), (B), (BETA), (C), (BIAS))
#define GEMM_BIAS_ACT_FP32_EXPECT(VALUE) ((VALUE) > 0.0F ? (VALUE) : 0.0F)

#include "gemm_bias_activation_fp32_test_template.h"