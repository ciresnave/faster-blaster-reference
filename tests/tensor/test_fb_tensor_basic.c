/*
 * test_fb_tensor_basic.c — Tensor Operations (Section 10)
 *
 * Tests core tensor contractions, matrix multiply wrappers, element-wise
 * operations, permutations, and reductions.
 */
#include "fb_tensor.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <string.h>

/* -------------------------------------------------------------------------
 * 10.2 GEMM special case
 * ------------------------------------------------------------------------- */

static void test_gemm_identity(void) {
    /* C = 1*I*I + 0*C  (2×2 identity) */
    float A[4] = { 1.0f, 0.0f, 0.0f, 1.0f };
    float B[4] = { 1.0f, 0.0f, 0.0f, 1.0f };
    float C[4] = { 0 };
    fb_status_t st = fb_tensor_gemm(2, 2, 2, 1.0f, A, B, 0.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gemm identity status");
    ASSERT_EQ_FLT(C[0], 1.0f, 1e-5f, "C[0,0] = 1");
    ASSERT_EQ_FLT(C[1], 0.0f, 1e-5f, "C[0,1] = 0");
    ASSERT_EQ_FLT(C[2], 0.0f, 1e-5f, "C[1,0] = 0");
    ASSERT_EQ_FLT(C[3], 1.0f, 1e-5f, "C[1,1] = 1");
}

static void test_gemm_known(void) {
    /* A={{1,2},{3,4}}, B={{5,6},{7,8}} → C={{19,22},{43,50}} */
    float A[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    float B[4] = { 5.0f, 6.0f, 7.0f, 8.0f };
    float C[4] = { 0 };
    fb_status_t st = fb_tensor_gemm(2, 2, 2, 1.0f, A, B, 0.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gemm_known status");
    ASSERT_EQ_FLT(C[0], 19.0f, 1e-4f, "C[0,0] = 19");
    ASSERT_EQ_FLT(C[1], 22.0f, 1e-4f, "C[0,1] = 22");
    ASSERT_EQ_FLT(C[2], 43.0f, 1e-4f, "C[1,0] = 43");
    ASSERT_EQ_FLT(C[3], 50.0f, 1e-4f, "C[1,1] = 50");
}

static void test_gemm_beta(void) {
    /* C = 1*A*B + 2*C_init */
    float A[4]      = { 1.0f, 0.0f, 0.0f, 1.0f };  /* identity */
    float B[4]      = { 3.0f, 4.0f, 5.0f, 6.0f };
    float C[4]      = { 1.0f, 1.0f, 1.0f, 1.0f };  /* C_init */
    fb_status_t st  = fb_tensor_gemm(2, 2, 2, 1.0f, A, B, 2.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gemm_beta status");
    /* C = B + 2*C_init = {3+2, 4+2, 5+2, 6+2} = {5,6,7,8} */
    ASSERT_EQ_FLT(C[0], 5.0f, 1e-4f, "beta: C[0]");
    ASSERT_EQ_FLT(C[1], 6.0f, 1e-4f, "beta: C[1]");
}

/* -------------------------------------------------------------------------
 * 10.2 GEMM double-precision variant
 * ------------------------------------------------------------------------- */

static void test_gemm_d(void) {
    double A[4] = { 1.0, 2.0, 3.0, 4.0 };
    double B[4] = { 5.0, 6.0, 7.0, 8.0 };
    double C[4] = { 0 };
    fb_status_t st = fb_tensor_gemm_d(2, 2, 2, 1.0, A, B, 0.0, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gemm_d status");
    ASSERT_EQ_DBL(C[0], 19.0, 1e-10, "gemm_d C[0,0] = 19");
    ASSERT_EQ_DBL(C[3], 50.0, 1e-10, "gemm_d C[1,1] = 50");
}

/* -------------------------------------------------------------------------
 * 10.4 Element-wise (Hadamard product)
 * ------------------------------------------------------------------------- */

static void test_hadamard(void) {
    int shape[1] = { 4 };
    float A[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    float B[4] = { 4.0f, 3.0f, 2.0f, 1.0f };
    float C[4] = { 0 };
    fb_status_t st = fb_tensor_hadamard(1, shape, 1.0f, A, B, 0.0f, C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "hadamard status");
    ASSERT_EQ_FLT(C[0], 4.0f,  1e-5f, "hadamard[0] = 4");
    ASSERT_EQ_FLT(C[1], 6.0f,  1e-5f, "hadamard[1] = 6");
    ASSERT_EQ_FLT(C[2], 6.0f,  1e-5f, "hadamard[2] = 6");
    ASSERT_EQ_FLT(C[3], 4.0f,  1e-5f, "hadamard[3] = 4");
}

/* -------------------------------------------------------------------------
 * 10.5 Permutation / transpose
 * ------------------------------------------------------------------------- */

static void test_transpose(void) {
    /* 2×3 matrix transposed → 3×2 */
    int shape_in[2]  = { 2, 3 };
    int perm[2]      = { 1, 0 };          /* swap dims */
    /* A = [[1,2,3],[4,5,6]] */
    float A[6] = { 1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f };
    float B[6] = { 0 };
    fb_status_t st = fb_tensor_permute(2, shape_in, A, perm, B);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "permute status");
    /* B[row=0,col=0] = A[0,0]=1, B[row=0,col=1]=A[1,0]=4
     * B[row=1,col=0] = A[0,1]=2, B[row=1,col=1]=A[1,1]=5
     * B[row=2,col=0] = A[0,2]=3, B[row=2,col=1]=A[1,2]=6
     */
    ASSERT_EQ_FLT(B[0], 1.0f, 1e-5f, "transpose B[0,0] = A[0,0] = 1");
    ASSERT_EQ_FLT(B[1], 4.0f, 1e-5f, "transpose B[0,1] = A[1,0] = 4");
    ASSERT_EQ_FLT(B[2], 2.0f, 1e-5f, "transpose B[1,0] = A[0,1] = 2");
    ASSERT_EQ_FLT(B[5], 6.0f, 1e-5f, "transpose B[2,1] = A[1,2] = 6");
}

/* -------------------------------------------------------------------------
 * 10.6 Reductions
 * ------------------------------------------------------------------------- */

static void test_reduce_sum(void) {
    int shape[1] = { 5 };
    float A[5]  = { 1.0f, 2.0f, 3.0f, 4.0f, 5.0f };
    float out[1] = { 0 };
    /* Must specify axis 0 explicitly to reduce all elements */
    int ax0[1] = { 0 };
    fb_status_t st = fb_tensor_reduce_sum(1, shape, A, 1, ax0, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_sum status");
    ASSERT_EQ_FLT(out[0], 15.0f, 1e-4f, "sum {1..5} = 15");
}

static void test_reduce_max(void) {
    int shape[1] = { 5 };
    float A[5]  = { 3.0f, 1.0f, 4.0f, 1.0f, 5.0f };
    float out[1] = { 0 };
    int ax0[1] = { 0 };
    fb_status_t st = fb_tensor_reduce_max(1, shape, A, 1, ax0, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_max status");
    ASSERT_EQ_FLT(out[0], 5.0f, 1e-5f, "max {3,1,4,1,5} = 5");
}

static void test_reduce_min(void) {
    int shape[1] = { 5 };
    float A[5]  = { 3.0f, 1.0f, 4.0f, 1.0f, 5.0f };
    float out[1] = { 0 };
    int ax0[1] = { 0 };
    fb_status_t st = fb_tensor_reduce_min(1, shape, A, 1, ax0, out);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "reduce_min status");
    ASSERT_EQ_FLT(out[0], 1.0f, 1e-5f, "min {3,1,4,1,5} = 1");
}

/* -------------------------------------------------------------------------
 * 10.1 General contraction (matrix multiply via modes)
 * ------------------------------------------------------------------------- */

static void test_contract_matmul(void) {
    /* C[i,j] = sum_k A[i,k] * B[k,j]  →  2×2 × 2×2 = 2×2 */
    int shape_A[2] = { 2, 2 }, shape_B[2] = { 2, 2 }, shape_C[2] = { 2, 2 };
    float A[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    float B[4] = { 1.0f, 0.0f, 0.0f, 1.0f };  /* B = identity */
    float C[4] = { 0 };
    /* modes: A[i,k], B[k,j] → C[i,j];  labels: i=0, k=1, j=2 */
    int modes_A[2] = { 0, 1 };
    int modes_B[2] = { 1, 2 };
    int modes_C[2] = { 0, 2 };
    fb_status_t st = fb_tensor_contract(2, shape_A, A,
                                        2, shape_B, B,
                                        2, shape_C, C,
                                        1.0f, 0.0f,
                                        modes_A, modes_B, modes_C);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "contract status");
    /* A * I = A */
    ASSERT_EQ_FLT(C[0], 1.0f, 1e-4f, "contract C[0,0] = 1");
    ASSERT_EQ_FLT(C[1], 2.0f, 1e-4f, "contract C[0,1] = 2");
    ASSERT_EQ_FLT(C[2], 3.0f, 1e-4f, "contract C[1,0] = 3");
    ASSERT_EQ_FLT(C[3], 4.0f, 1e-4f, "contract C[1,1] = 4");
}

/* =========================================================================
 * main
 * ========================================================================= */

int main(void) {
    printf("=== fb_tensor tests (Section 10) ===\n");

    test_gemm_identity();
    test_gemm_known();
    test_gemm_beta();
    test_gemm_d();
    test_hadamard();
    test_transpose();
    test_reduce_sum();
    test_reduce_max();
    test_reduce_min();
    test_contract_matmul();

    printf("Results: %d/%d passed\n",
           global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
