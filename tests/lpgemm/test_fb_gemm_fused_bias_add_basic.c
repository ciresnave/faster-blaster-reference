#include "fb_lpgemm.h"
#include "test_common.h"

static void test_gemm_fused_bias_add_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_fused_bias_add rejects invalid arguments");

    float a[1] = {1.0F};
    float b[1] = {1.0F};
    float c[1] = {0.0F};
    float bias[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gemm_fused_bias_add(0, 1, 1, 1.0F, a, b, 0.0F, c, bias), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_fused_bias_add zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_fused_bias_add(1, 1, 1, 1.0F, NULL, b, 0.0F, c, bias), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_fused_bias_add null-a status");
}

static void test_gemm_fused_bias_add_adds_bias(void) {
    TEST_CASE("fb_gemm_fused_bias_add adds column bias");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {2.0F, 0.0F, 0.0F, 3.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {1.0F, 2.0F};
    float expected[4] = {3.0F, 2.0F, 1.0F, 5.0F};

    ASSERT_EQ_INT((int)fb_gemm_fused_bias_add(2, 2, 2, 1.0F, a, b, 0.0F, c, bias), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fused_bias_add numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_fused_bias_add numeric result");
}

static void test_gemm_fused_bias_add_beta_accumulates(void) {
    TEST_CASE("fb_gemm_fused_bias_add applies beta before bias");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float c[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    float bias[2] = {1.0F, 2.0F};
    float expected[4] = {3.0F, 3.0F, 2.0F, 4.0F};

    ASSERT_EQ_INT((int)fb_gemm_fused_bias_add(2, 2, 2, 1.0F, a, b, 1.0F, c, bias), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fused_bias_add beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_fused_bias_add beta result");
}

int main(void) {
    TEST_SUITE("fb_gemm_fused_bias_add_basic");
    test_gemm_fused_bias_add_rejects_invalid_args();
    test_gemm_fused_bias_add_adds_bias();
    test_gemm_fused_bias_add_beta_accumulates();
    print_test_summary("fb_gemm_fused_bias_add_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}