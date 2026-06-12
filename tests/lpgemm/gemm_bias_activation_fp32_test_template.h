#include "test_common.h"

#if defined(GEMM_BIAS_ACT_FP32_LABEL) && defined(GEMM_BIAS_ACT_FP32_CALL) && defined(GEMM_BIAS_ACT_FP32_EXPECT)

static void test_gemm_bias_act_fp32_rejects_invalid_args(void) {
    TEST_CASE(GEMM_BIAS_ACT_FP32_LABEL " rejects invalid arguments");

    float a[1] = {1.0f};
    float b[1] = {1.0f};
    float c[1] = {0.0f};
    float bias[1] = {0.0f};

    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_FP32_CALL(0, 1, 1, 1.0f, a, b, 0.0f, c, bias), (int)FB_STATUS_INVALID_ARG,
                  GEMM_BIAS_ACT_FP32_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_FP32_CALL(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias), (int)FB_STATUS_INVALID_ARG,
                  GEMM_BIAS_ACT_FP32_LABEL " null-a status");
}

static void test_gemm_bias_act_fp32_numeric(void) {
    TEST_CASE(GEMM_BIAS_ACT_FP32_LABEL " activation output");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {-2.0f, 0.0f, 0.0f, 3.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float bias[2] = {1.0f, -1.0f};
    float base[4] = {-1.0f, -1.0f, 1.0f, 2.0f};
    float expected[4];

    for (int index = 0; index < 4; index++) {
        expected[index] = GEMM_BIAS_ACT_FP32_EXPECT(base[index]);
    }

    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_FP32_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c, bias), (int)FB_STATUS_SUCCESS,
                  GEMM_BIAS_ACT_FP32_LABEL " numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-3f), GEMM_BIAS_ACT_FP32_LABEL " numeric result");
}

static void test_gemm_bias_act_fp32_beta_path(void) {
    TEST_CASE(GEMM_BIAS_ACT_FP32_LABEL " beta accumulation");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float c[4] = {2.0f, -2.0f, 2.0f, -2.0f};
    float bias[2] = {0.0f, 0.0f};
    float base[4] = {3.0f, -2.0f, 2.0f, -1.0f};
    float expected[4];

    for (int index = 0; index < 4; index++) {
        expected[index] = GEMM_BIAS_ACT_FP32_EXPECT(base[index]);
    }

    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_FP32_CALL(2, 2, 2, 1.0f, a, b, 1.0f, c, bias), (int)FB_STATUS_SUCCESS,
                  GEMM_BIAS_ACT_FP32_LABEL " beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-3f), GEMM_BIAS_ACT_FP32_LABEL " beta result");
}

int main(void) {
    TEST_SUITE(GEMM_BIAS_ACT_FP32_LABEL "_basic");
    test_gemm_bias_act_fp32_rejects_invalid_args();
    test_gemm_bias_act_fp32_numeric();
    test_gemm_bias_act_fp32_beta_path();
    print_test_summary(GEMM_BIAS_ACT_FP32_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif