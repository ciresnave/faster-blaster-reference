#include "fb_lpgemm.h"

#define LPGEMM_BF16_LABEL "fb_lpgemm_bf16"
#define LPGEMM_BF16_TO_F32_CALL(M, N, K, ALPHA, A, B, BETA, C)                                                         \
    fb_lpgemm_bf16((M), (N), (K), (ALPHA), (A), (B), (BETA), (C))

#include "lpgemm_bf16_to_f32_test_template.h"