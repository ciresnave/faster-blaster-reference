#include "fb_lpgemm.h"
#include "test_common.h"

static void test_gemm_int4_group_quant_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_int4_group_quant rejects invalid arguments");

    float a[1] = {1.0F};
    float b[1] = {1.0F};
    float c[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gemm_int4_group_quant(0, 1, 1, 1.0F, a, b, 0.0F, c, NULL, NULL, 0),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_int4_group_quant zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_int4_group_quant(1, 1, 1, 1.0F, NULL, b, 0.0F, c, NULL, NULL, 0),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_int4_group_quant null-a status");
}

static void test_gemm_int4_group_quant_numeric_with_null_quant_params(void) {
    TEST_CASE("fb_gemm_int4_group_quant computes with null quant params");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float expected[4] = {5.0F, 6.0F, 7.0F, 8.0F};

    ASSERT_EQ_INT((int)fb_gemm_int4_group_quant(2, 2, 2, 1.0F, a, b, 0.0F, c, NULL, NULL, 0), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_int4_group_quant numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_int4_group_quant numeric result");
}

static void test_gemm_int4_group_quant_beta_accumulates(void) {
    TEST_CASE("fb_gemm_int4_group_quant applies alpha beta path");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {3.0F, 0.0F, 0.0F, 3.0F};
    float c[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float scales[2] = {0.25F, 0.25F};
    float zeros[2] = {0.0F, 0.0F};
    float expected[4] = {7.0F, 1.0F, 1.0F, 7.0F};

    ASSERT_EQ_INT((int)fb_gemm_int4_group_quant(2, 2, 2, 2.0F, a, b, 1.0F, c, scales, zeros, 8), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_int4_group_quant beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_int4_group_quant beta result");
}

int main(void) {
    TEST_SUITE("fb_gemm_int4_group_quant_basic");
    test_gemm_int4_group_quant_rejects_invalid_args();
    test_gemm_int4_group_quant_numeric_with_null_quant_params();
    test_gemm_int4_group_quant_beta_accumulates();
    print_test_summary("fb_gemm_int4_group_quant_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}