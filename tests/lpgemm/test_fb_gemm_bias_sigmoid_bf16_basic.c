#include "fb_lpgemm.h"

#define GEMM_BIAS_ACT_BF16_LABEL "fb_gemm_bias_sigmoid_bf16"
#define GEMM_BIAS_ACT_BF16_CALL(M, N, K, ALPHA, A, B, BETA, C, BIAS)                                                   \
    fb_gemm_bias_sigmoid_bf16((M), (N), (K), (ALPHA), (A), (B), (BETA), (C), (BIAS))
#define GEMM_BIAS_ACT_BF16_EXPECT(VALUE) lpgemm_test_sigmoid((VALUE))

#include "gemm_bias_activation_bf16_test_template.h"