/*
 * test_fb_lpgemm_basic.c — Low-Precision GEMM & Quantization (Section 16)
 *
 * Tests FP32, INT8, batch, and fused (bias+activation) GEMM variants.
 */
#include "fb_lpgemm.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <stdint.h>
#include <string.h>

/* -------------------------------------------------------------------------
 * 16.1 FP32 GEMM
 * ------------------------------------------------------------------------- */

static void test_fp32_known(void) {
    /* Same 2×2 case used in tensor tests: {{1,2},{3,4}} × {{5,6},{7,8}} */
    float A[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    float B[4] = { 5.0f, 6.0f, 7.0f, 8.0f };
    float C[4] = { 0 };
    fb_status_t st = fb_lpgemm_fp32(2, 2, 2, 1.0f, A, B, 0.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "lpgemm_fp32 status");
    ASSERT_EQ_FLT(C[0], 19.0f, 1e-4f, "fp32 C[0,0] = 19");
    ASSERT_EQ_FLT(C[1], 22.0f, 1e-4f, "fp32 C[0,1] = 22");
    ASSERT_EQ_FLT(C[2], 43.0f, 1e-4f, "fp32 C[1,0] = 43");
    ASSERT_EQ_FLT(C[3], 50.0f, 1e-4f, "fp32 C[1,1] = 50");
}

static void test_fp32_alpha_beta(void) {
    /* alpha=2, beta=1: C = 2*A*B + C */
    float A[4] = { 1.0f, 0.0f, 0.0f, 1.0f };  /* identity */
    float B[4] = { 3.0f, 0.0f, 0.0f, 3.0f };
    float C[4] = { 1.0f, 1.0f, 1.0f, 1.0f };
    fb_status_t st = fb_lpgemm_fp32(2, 2, 2, 2.0f, A, B, 1.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 alpha/beta status");
    /* C = 2*diag(3,3) + I = diag(7,7); off-diag = 2*0 + 1 = 1 */
    ASSERT_EQ_FLT(C[0], 7.0f, 1e-4f, "alpha_beta C[0,0]");
    ASSERT_EQ_FLT(C[1], 1.0f, 1e-4f, "alpha_beta C[0,1]");
    ASSERT_EQ_FLT(C[3], 7.0f, 1e-4f, "alpha_beta C[1,1]");
}

/* -------------------------------------------------------------------------
 * 16.1 INT8 → INT32 GEMM
 * ------------------------------------------------------------------------- */

static void test_int8_known(void) {
    int8_t A[4]   = { 1, 2, 3, 4 };
    int8_t B[4]   = { 5, 6, 7, 8 };
    int32_t C[4]  = { 0 };
    fb_status_t st = fb_lpgemm_int8(2, 2, 2, 1.0f, A, B, 0.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "lpgemm_int8 status");
    ASSERT_EQ_INT(C[0], 19, "int8 C[0,0] = 19");
    ASSERT_EQ_INT(C[1], 22, "int8 C[0,1] = 22");
    ASSERT_EQ_INT(C[2], 43, "int8 C[1,0] = 43");
    ASSERT_EQ_INT(C[3], 50, "int8 C[1,1] = 50");
}

static void test_int8_fp32_output(void) {
    int8_t A[4]  = { 2, 0, 0, 2 };   /* 2*identity */
    int8_t B[4]  = { 3, 0, 0, 3 };   /* 3*identity */
    float  C[4]  = { 0 };
    /* scale=1: output = rescaled int32 result */
    fb_status_t st = fb_lpgemm_int8_fp32(2, 2, 2, 1.0f, A, B, 0.0f, C, 1.0f);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "int8_fp32 status");
    /* 2*I × 3*I = 6*I; scale=1 */
    ASSERT_EQ_FLT(C[0], 6.0f, 1e-4f, "int8_fp32 C[0,0] = 6");
    ASSERT_EQ_FLT(C[1], 0.0f, 1e-4f, "int8_fp32 C[0,1] = 0");
    ASSERT_EQ_FLT(C[3], 6.0f, 1e-4f, "int8_fp32 C[1,1] = 6");
}

/* -------------------------------------------------------------------------
 * 16.1b Batch GEMM
 * ------------------------------------------------------------------------- */

static void test_batch_gemm_fp32(void) {
    float A0[4] = { 1.0f, 0.0f, 0.0f, 1.0f };
    float B0[4] = { 2.0f, 3.0f, 4.0f, 5.0f };
    float C0[4] = { 0 };
    float A1[4] = { 2.0f, 0.0f, 0.0f, 2.0f };
    float B1[4] = { 1.0f, 1.0f, 1.0f, 1.0f };
    float C1[4] = { 0 };
    const float *Av[2] = { A0, A1 };
    const float *Bv[2] = { B0, B1 };
    float       *Cv[2] = { C0, C1 };
    fb_status_t st = fb_batch_gemm_fp32(2, 2, 2, 2, 1.0f, Av, Bv, 0.0f, Cv);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "batch_gemm status");
    /* batch 0: I × B = B */
    ASSERT_EQ_FLT(C0[0], 2.0f, 1e-4f, "batch[0] C[0,0]=2");
    ASSERT_EQ_FLT(C0[1], 3.0f, 1e-4f, "batch[0] C[0,1]=3");
    /* batch 1: 2I × ones = 2*ones → all 2 */
    ASSERT_EQ_FLT(C1[0], 2.0f, 1e-4f, "batch[1] C[0,0]=2");
    ASSERT_EQ_FLT(C1[3], 2.0f, 1e-4f, "batch[1] C[1,1]=2");
}

static void test_batch_strided_fp32(void) {
    /* 2 identity matrices back-to-back, stride=4 */
    float A[8] = { 1.0f, 0.0f, 0.0f, 1.0f,  1.0f, 0.0f, 0.0f, 1.0f };
    float B[8] = { 5.0f, 6.0f, 7.0f, 8.0f,  5.0f, 6.0f, 7.0f, 8.0f };
    float C[8] = { 0 };
    fb_status_t st = fb_batch_gemm_strided_fp32(2, 2, 2, 2,
                                                1.0f, A, 4, B, 4,
                                                0.0f, C, 4);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "strided_batch status");
    /* I × B = B for both batches */
    ASSERT_EQ_FLT(C[0], 5.0f, 1e-4f, "strided b0 C[0]");
    ASSERT_EQ_FLT(C[3], 8.0f, 1e-4f, "strided b0 C[3]");
    ASSERT_EQ_FLT(C[4], 5.0f, 1e-4f, "strided b1 C[0]");
    ASSERT_EQ_FLT(C[7], 8.0f, 1e-4f, "strided b1 C[3]");
}

/* -------------------------------------------------------------------------
 * 16.2 Fused GEMM + bias + ReLU
 * ------------------------------------------------------------------------- */

static void test_gemm_bias_relu(void) {
    /* A=I, B=-2*I, bias=[1,1] → output before relu=[-1,-1] → after relu=[0,0] */
    float A[4]    = { 1.0f, 0.0f, 0.0f, 1.0f };
    float B[4]    = {-2.0f, 0.0f, 0.0f,-2.0f };
    float bias[2] = { 1.0f, 1.0f };
    float C[4]    = { 0 };
    fb_status_t st = fb_gemm_bias_relu_fp32(2, 2, 2, 1.0f, A, B, 0.0f, C, bias);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gemm_bias_relu status");
    /* (-2+1)=-1 → relu → 0 on diagonal, off-diag stays 0+0=0 → relu → 0 */
    ASSERT_EQ_FLT(C[0], 0.0f, 1e-4f, "bias_relu C[0]≥0 (clamped)");
    ASSERT_EQ_FLT(C[3], 0.0f, 1e-4f, "bias_relu C[3]≥0 (clamped)");
    /* All outputs must be non-negative (relu) */
    for (int i = 0; i < 4; i++) {
        ASSERT_TRUE(C[i] >= 0.0f, "bias_relu: all outputs >= 0");
    }
}

/* =========================================================================
 * main
 * ========================================================================= */

int main(void) {
    printf("=== fb_lpgemm tests (Section 16) ===\n");

    test_fp32_known();
    test_fp32_alpha_beta();
    test_int8_known();
    test_int8_fp32_output();
    test_batch_gemm_fp32();
    test_batch_strided_fp32();
    test_gemm_bias_relu();

    printf("Results: %d/%d passed\n",
           global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
