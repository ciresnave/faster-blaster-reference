#include "fb_lpgemm.h"

#define LPGEMM_INT8_I32_LABEL "fb_lpgemm_int8"
#define LPGEMM_INT8_TO_I32_CALL(M, N, K, ALPHA, A, B, BETA, C)                                                         \
    fb_lpgemm_int8((M), (N), (K), (ALPHA), (A), (B), (BETA), (C))

#include "lpgemm_int8_i32_test_template.h"