#include "fb_lpgemm.h"
#include "test_common.h"

static void test_gemm_bias_layernorm_fp32_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_bias_layernorm_fp32 rejects invalid arguments");

    float a[1] = {1.0f};
    float b[1] = {1.0f};
    float c[1] = {0.0f};
    float bias[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_fp32(0, 1, 1, 1.0f, a, b, 0.0f, c, bias, NULL, NULL, 1.0e-5f),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_layernorm_fp32 zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_fp32(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias, NULL, NULL, 1.0e-5f),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_bias_layernorm_fp32 null-a status");
}

static void test_gemm_bias_layernorm_fp32_normalizes_rows(void) {
    TEST_CASE("fb_gemm_bias_layernorm_fp32 normalizes each row");

    float a[2] = {1.0f, 0.0f};
    float b[4] = {1.0f, 3.0f, 0.0f, 0.0f};
    float c[2] = {0.0f, 0.0f};
    float bias[2] = {0.0f, 0.0f};
    float expected[2] = {-1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_fp32(1, 2, 2, 1.0f, a, b, 0.0f, c, bias, NULL, NULL, 1.0e-5f),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_layernorm_fp32 normalize status");
    ASSERT_TRUE(compare_float_array(c, expected, 2, 1.0e-3f), "fb_gemm_bias_layernorm_fp32 normalize result");
}

static void test_gemm_bias_layernorm_fp32_applies_gamma_and_beta(void) {
    TEST_CASE("fb_gemm_bias_layernorm_fp32 applies gamma and beta");

    float a[2] = {1.0f, 0.0f};
    float b[4] = {1.0f, 3.0f, 0.0f, 0.0f};
    float c[2] = {0.0f, 0.0f};
    float bias[2] = {0.0f, 0.0f};
    float gamma[2] = {2.0f, 0.5f};
    float beta_ln[2] = {1.0f, -1.0f};
    float expected[2] = {-1.0f, -0.5f};

    ASSERT_EQ_INT((int)fb_gemm_bias_layernorm_fp32(1, 2, 2, 1.0f, a, b, 0.0f, c, bias, gamma, beta_ln, 1.0e-5f),
                  (int)FB_STATUS_SUCCESS, "fb_gemm_bias_layernorm_fp32 affine status");
    ASSERT_TRUE(compare_float_array(c, expected, 2, 1.0e-3f), "fb_gemm_bias_layernorm_fp32 affine result");
}

int main(void) {
    TEST_SUITE("fb_gemm_bias_layernorm_fp32_basic");
    test_gemm_bias_layernorm_fp32_rejects_invalid_args();
    test_gemm_bias_layernorm_fp32_normalizes_rows();
    test_gemm_bias_layernorm_fp32_applies_gamma_and_beta();
    print_test_summary("fb_gemm_bias_layernorm_fp32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}