#include "fb_lpgemm.h"

#define LPGEMM_LABEL "fb_lpgemm_fp32"
#define LPGEMM_CALL(M, N, K, ALPHA, A, B, BETA, C) fb_lpgemm_fp32((M), (N), (K), (ALPHA), (A), (B), (BETA), (C))

#include "lpgemm_fp32_test_template.h"