#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"

#define GEMM_BIAS_ACT_FP32_LABEL "fb_gemm_fused_swish"
#define GEMM_BIAS_ACT_FP32_CALL(M, N, K, ALPHA, A, B, BETA, C, BIAS)                                                   \
    fb_gemm_fused_swish((M), (N), (K), (ALPHA), (A), (B), (BETA), (C), (BIAS))
#define GEMM_BIAS_ACT_FP32_EXPECT(VALUE) lpgemm_test_silu((VALUE))

#include "gemm_bias_activation_fp32_test_template.h"