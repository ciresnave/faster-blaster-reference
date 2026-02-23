/*
 * test_fb_gemm_unified_basic.c — 2×2 single-precision GEMM
 */
#include "fb_unified.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_gemm_unified tests ===\n");

    /*
     * C = A * B  with A = [[1,2],[3,4]], B = [[5,6],[7,8]]
     * Expected: C = [[1*5+2*7, 1*6+2*8],[3*5+4*7, 3*6+4*8]]
     *             = [[19, 22],[43, 50]]
     */
    float A[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float B[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float C[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float alpha = 1.0f, beta = 0.0f;

    fb_status_t st =
        fb_gemm_unified(FB_PREC_FP32, FB_BATCH_SINGLE, 1, FB_FUSION_NONE, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                        FB_TRANS_NO, FB_TRANS_NO, 2, 2, 2, &alpha, A, 2, 0, B, 2, 0, &beta, C, 2, 0, NULL);

    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_gemm_unified status");
    ASSERT_EQ_FLT(C[0], 19.0f, 1e-4f, "C[0,0]=19");
    ASSERT_EQ_FLT(C[1], 22.0f, 1e-4f, "C[0,1]=22");
    ASSERT_EQ_FLT(C[2], 43.0f, 1e-4f, "C[1,0]=43");
    ASSERT_EQ_FLT(C[3], 50.0f, 1e-4f, "C[1,1]=50");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
