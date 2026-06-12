#include "fb_lpgemm.h"

#define LPGEMM_INT8_F32_LABEL "fb_lpgemm_int8_fp32"
#define LPGEMM_INT8_TO_F32_CALL(M, N, K, ALPHA, A, B, BETA, C, SCALE)                                                  \
    fb_lpgemm_int8_fp32((M), (N), (K), (ALPHA), (A), (B), (BETA), (C), (SCALE))

#include "lpgemm_int8_f32_test_template.h"