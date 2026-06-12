#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"

#define GEMM_BIAS_ACT_FP32_LABEL "fb_gemm_bias_sigmoid_fp32"
#define GEMM_BIAS_ACT_FP32_CALL(M, N, K, ALPHA, A, B, BETA, C, BIAS)                                                   \
    fb_gemm_bias_sigmoid_fp32((M), (N), (K), (ALPHA), (A), (B), (BETA), (C), (BIAS))
#define GEMM_BIAS_ACT_FP32_EXPECT(VALUE) lpgemm_test_sigmoid((VALUE))

#include "gemm_bias_activation_fp32_test_template.h"