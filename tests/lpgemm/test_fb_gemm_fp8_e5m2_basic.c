#include "fb_lpgemm.h"

#define LPGEMM_LABEL "fb_gemm_fp8_e5m2"
#define LPGEMM_CALL(M, N, K, ALPHA, A, B, BETA, C) fb_gemm_fp8_e5m2((M), (N), (K), (ALPHA), (A), (B), (BETA), (C))

#include "lpgemm_fp32_test_template.h"