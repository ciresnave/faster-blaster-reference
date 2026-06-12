#include "fb_lpgemm.h"
#include "test_common.h"

static void test_batch_gemm_fp32_rejects_invalid_args(void) {
    TEST_CASE("fb_batch_gemm_fp32 rejects invalid arguments");

    const float *a[1] = {NULL};
    const float *b[1] = {NULL};
    float *c[1] = {NULL};

    ASSERT_EQ_INT((int)fb_batch_gemm_fp32(0, 1, 1, 1, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_fp32 zero batch status");
    ASSERT_EQ_INT((int)fb_batch_gemm_fp32(1, 1, 1, 1, 1.0f, NULL, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_fp32 null-a status");
}

static void test_batch_gemm_fp32_numeric(void) {
    TEST_CASE("fb_batch_gemm_fp32 computes batched products");

    float a0[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float c0[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float a1[4] = {2.0f, 0.0f, 0.0f, 2.0f};
    float b1[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float c1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    const float *a[2] = {a0, a1};
    const float *b[2] = {b0, b1};
    float *c[2] = {c0, c1};
    float expected0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float expected1[4] = {2.0f, 2.0f, 2.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_fp32(2, 2, 2, 2, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_fp32 numeric status");
    ASSERT_TRUE(compare_float_array(c0, expected0, 4, 1.0e-4f), "fb_batch_gemm_fp32 batch0 result");
    ASSERT_TRUE(compare_float_array(c1, expected1, 4, 1.0e-4f), "fb_batch_gemm_fp32 batch1 result");
}

static void test_batch_gemm_fp32_beta_accumulates(void) {
    TEST_CASE("fb_batch_gemm_fp32 applies beta to each batch");

    float a0[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b0[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float c0[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    const float *a[1] = {a0};
    const float *b[1] = {b0};
    float *c[1] = {c0};
    float expected[4] = {2.0f, 1.0f, 1.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_fp32(1, 2, 2, 2, 1.0f, a, b, 1.0f, c), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_fp32 beta status");
    ASSERT_TRUE(compare_float_array(c0, expected, 4, 1.0e-4f), "fb_batch_gemm_fp32 beta result");
}

int main(void) {
    TEST_SUITE("fb_batch_gemm_fp32_basic");
    test_batch_gemm_fp32_rejects_invalid_args();
    test_batch_gemm_fp32_numeric();
    test_batch_gemm_fp32_beta_accumulates();
    print_test_summary("fb_batch_gemm_fp32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}