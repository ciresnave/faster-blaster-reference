#include "fb_lpgemm.h"
#include "test_common.h"

static void test_gemm_bias_residual_relu_fp32_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_bias_residual_relu_fp32 rejects invalid arguments");

    float a[1] = {1.0f};
    float b[1] = {1.0f};
    float c[1] = {0.0f};
    float bias[1] = {0.0f};
    float residual[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_fp32(0, 1, 1, 1.0f, a, b, 0.0f, c, bias, residual),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_residual_relu_fp32 zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_fp32(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias, residual),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_residual_relu_fp32 null-a status");
}

static void test_gemm_bias_residual_relu_fp32_numeric(void) {
    TEST_CASE("fb_gemm_bias_residual_relu_fp32 adds residual then relu");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {-2.0f, 0.0f, 0.0f, 1.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float bias[2] = {1.0f, 0.0f};
    float residual[4] = {0.5f, 0.5f, 0.5f, 0.5f};
    float expected[4] = {0.0f, 0.5f, 1.5f, 1.5f};

    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_fp32(2, 2, 2, 1.0f, a, b, 0.0f, c, bias, residual),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_residual_relu_fp32 numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), "fb_gemm_bias_residual_relu_fp32 numeric result");
}

static void test_gemm_bias_residual_relu_fp32_beta_accumulates(void) {
    TEST_CASE("fb_gemm_bias_residual_relu_fp32 applies beta before relu");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float bias[2] = {0.0f, 0.0f};
    float residual[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float expected[4] = {2.0f, 1.0f, 1.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_fp32(2, 2, 2, 1.0f, a, b, 1.0f, c, bias, residual),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_residual_relu_fp32 beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), "fb_gemm_bias_residual_relu_fp32 beta result");
}

int main(void) {
    TEST_SUITE("fb_gemm_bias_residual_relu_fp32_basic");
    test_gemm_bias_residual_relu_fp32_rejects_invalid_args();
    test_gemm_bias_residual_relu_fp32_numeric();
    test_gemm_bias_residual_relu_fp32_beta_accumulates();
    print_test_summary("fb_gemm_bias_residual_relu_fp32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}