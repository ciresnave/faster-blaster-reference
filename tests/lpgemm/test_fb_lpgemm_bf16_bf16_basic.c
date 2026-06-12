#include "fb_lpgemm.h"

#define LPGEMM_BF16_BF16_LABEL "fb_lpgemm_bf16_bf16"
#define LPGEMM_BF16_TO_BF16_CALL(M, N, K, ALPHA, A, B, BETA, C)                                                        \
    fb_lpgemm_bf16_bf16((M), (N), (K), (ALPHA), (A), (B), (BETA), (C))

#include "lpgemm_bf16_to_bf16_test_template.h"