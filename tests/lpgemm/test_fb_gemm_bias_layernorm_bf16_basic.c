#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"
#include "test_common.h"


static void test_gemm_bias_layernorm_bf16_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_bias_layernorm_bf16 rejects invalid arguments");

    uint16_t a[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    uint16_t b[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    float c[1] = {0.0f};
    uint16_t bias[1] = {lpgemm_test_f32_to_bf16(0.0f)};

    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_bf16(0, 1, 1, 1.0f, a, b, 0.0f, c, bias, NULL, NULL, 1.0e-5f),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_layernorm_bf16 zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_bf16(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias, NULL, NULL, 1.0e-5f),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_layernorm_bf16 null-a status");
}

static void test_gemm_bias_layernorm_bf16_normalizes_rows(void) {
    TEST_CASE("fb_gemm_bias_layernorm_bf16 normalizes each row");

    uint16_t a[2] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(3.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    float c[2] = {0.0f, 0.0f};
    uint16_t bias[2] = {
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    float expected[2] = {-1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_bf16(1, 2, 2, 1.0f, a, b, 0.0f, c, bias, NULL, NULL, 1.0e-5f),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_layernorm_bf16 normalize status");
    ASSERT_TRUE(compare_float_array(c, expected, 2, 2.5e-2f), "fb_gemm_bias_layernorm_bf16 normalize result");
}

static void test_gemm_bias_layernorm_bf16_applies_gamma_and_beta(void) {
    TEST_CASE("fb_gemm_bias_layernorm_bf16 applies gamma and beta");

    uint16_t a[2] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(3.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    float c[2] = {0.0f, 0.0f};
    uint16_t bias[2] = {
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    float gamma[2] = {2.0f, 0.5f};
    float beta_ln[2] = {1.0f, -1.0f};
    float expected[2] = {-1.0f, -0.5f};

    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_bf16(1, 2, 2, 1.0f, a, b, 0.0f, c, bias, gamma, beta_ln, 1.0e-5f),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_layernorm_bf16 affine status");
    ASSERT_TRUE(compare_float_array(c, expected, 2, 2.5e-2f), "fb_gemm_bias_layernorm_bf16 affine result");
}

int main(void) {
    TEST_SUITE("fb_gemm_bias_layernorm_bf16_basic");
    test_gemm_bias_layernorm_bf16_rejects_invalid_args();
    test_gemm_bias_layernorm_bf16_normalizes_rows();
    test_gemm_bias_layernorm_bf16_applies_gamma_and_beta();
    print_test_summary("fb_gemm_bias_layernorm_bf16_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}