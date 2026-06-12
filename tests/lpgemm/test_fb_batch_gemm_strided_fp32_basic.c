#include "fb_lpgemm.h"
#include "test_common.h"

static void test_batch_gemm_strided_fp32_rejects_invalid_args(void) {
    TEST_CASE("fb_batch_gemm_strided_fp32 rejects invalid arguments");

    float a[1] = {1.0f};
    float b[1] = {1.0f};
    float c[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_fp32(0, 1, 1, 1, 1.0f, a, 1, b, 1, 0.0f, c, 1), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_strided_fp32 zero batch status");
    ASSERT_EQ_INT((int)fb_batch_gemm_strided_fp32(1, 1, 1, 1, 1.0f, NULL, 1, b, 1, 0.0f, c, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_batch_gemm_strided_fp32 null-a status");
}

static void test_batch_gemm_strided_fp32_numeric(void) {
    TEST_CASE("fb_batch_gemm_strided_fp32 computes strided products");

    float a[8] = {1.0f, 0.0f, 0.0f, 1.0f, 2.0f, 0.0f, 0.0f, 2.0f};
    float b[8] = {1.0f, 2.0f, 3.0f, 4.0f, 1.0f, 1.0f, 1.0f, 1.0f};
    float c[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float expected0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float expected1[4] = {2.0f, 2.0f, 2.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_fp32(2, 2, 2, 2, 1.0f, a, 4, b, 4, 0.0f, c, 4), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_strided_fp32 numeric status");
    ASSERT_TRUE(compare_float_array(c, expected0, 4, 1.0e-4f), "fb_batch_gemm_strided_fp32 batch0 result");
    ASSERT_TRUE(compare_float_array(c + 4, expected1, 4, 1.0e-4f), "fb_batch_gemm_strided_fp32 batch1 result");
}

static void test_batch_gemm_strided_fp32_beta_accumulates(void) {
    TEST_CASE("fb_batch_gemm_strided_fp32 applies beta to each stride");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float expected[4] = {2.0f, 1.0f, 1.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_fp32(1, 2, 2, 2, 1.0f, a, 4, b, 4, 1.0f, c, 4), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_strided_fp32 beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), "fb_batch_gemm_strided_fp32 beta result");
}

int main(void) {
    TEST_SUITE("fb_batch_gemm_strided_fp32_basic");
    test_batch_gemm_strided_fp32_rejects_invalid_args();
    test_batch_gemm_strided_fp32_numeric();
    test_batch_gemm_strided_fp32_beta_accumulates();
    print_test_summary("fb_batch_gemm_strided_fp32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}