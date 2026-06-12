#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"
#include "test_common.h"


static void test_gemm_bias_residual_relu_bf16_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_bias_residual_relu_bf16 rejects invalid arguments");

    uint16_t a[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    uint16_t b[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    float c[1] = {0.0f};
    uint16_t bias[1] = {lpgemm_test_f32_to_bf16(0.0f)};
    uint16_t residual[1] = {lpgemm_test_f32_to_bf16(0.0f)};

    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_bf16(0, 1, 1, 1.0f, a, b, 0.0f, c, bias, residual),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_residual_relu_bf16 zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_bf16(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias, residual),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_residual_relu_bf16 null-a status");
}

static void test_gemm_bias_residual_relu_bf16_numeric(void) {
    TEST_CASE("fb_gemm_bias_residual_relu_bf16 adds residual then relu");

    uint16_t a[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(-2.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    uint16_t bias[2] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    uint16_t residual[4] = {
        lpgemm_test_f32_to_bf16(0.5f),
        lpgemm_test_f32_to_bf16(0.5f),
        lpgemm_test_f32_to_bf16(0.5f),
        lpgemm_test_f32_to_bf16(0.5f),
    };
    float expected[4] = {0.0f, 0.5f, 1.5f, 1.5f};

    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_bf16(2, 2, 2, 1.0f, a, b, 0.0f, c, bias, residual),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_residual_relu_bf16 numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-2f), "fb_gemm_bias_residual_relu_bf16 numeric result");
}

static void test_gemm_bias_residual_relu_bf16_beta_accumulates(void) {
    TEST_CASE("fb_gemm_bias_residual_relu_bf16 applies beta before relu");

    uint16_t a[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    uint16_t bias[2] = {
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    uint16_t residual[4] = {
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    float expected[4] = {2.0f, 1.0f, 1.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_gemm_bias_residual_relu_bf16(2, 2, 2, 1.0f, a, b, 1.0f, c, bias, residual),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_residual_relu_bf16 beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-2f), "fb_gemm_bias_residual_relu_bf16 beta result");
}

int main(void) {
    TEST_SUITE("fb_gemm_bias_residual_relu_bf16_basic");
    test_gemm_bias_residual_relu_bf16_rejects_invalid_args();
    test_gemm_bias_residual_relu_bf16_numeric();
    test_gemm_bias_residual_relu_bf16_beta_accumulates();
    print_test_summary("fb_gemm_bias_residual_relu_bf16_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}