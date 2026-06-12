#include "lpgemm_test_helpers.h"
#include "test_common.h"

#if defined(GEMM_BIAS_ACT_BF16_LABEL) && defined(GEMM_BIAS_ACT_BF16_CALL) && defined(GEMM_BIAS_ACT_BF16_EXPECT)

static void test_gemm_bias_act_bf16_rejects_invalid_args(void) {
    TEST_CASE(GEMM_BIAS_ACT_BF16_LABEL " rejects invalid arguments");

    uint16_t a[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    uint16_t b[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    float c[1] = {0.0f};
    uint16_t bias[1] = {lpgemm_test_f32_to_bf16(0.0f)};

    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_BF16_CALL(0, 1, 1, 1.0f, a, b, 0.0f, c, bias), (int)FB_STATUS_INVALID_ARG,
                  GEMM_BIAS_ACT_BF16_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_BF16_CALL(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias), (int)FB_STATUS_INVALID_ARG,
                  GEMM_BIAS_ACT_BF16_LABEL " null-a status");
}

static void test_gemm_bias_act_bf16_numeric(void) {
    TEST_CASE(GEMM_BIAS_ACT_BF16_LABEL " activation output");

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
        lpgemm_test_f32_to_bf16(3.0f),
    };
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    uint16_t bias[2] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(-1.0f),
    };
    float base[4] = {-1.0f, -1.0f, 1.0f, 2.0f};
    float expected[4];

    for (int index = 0; index < 4; index++) {
        expected[index] = GEMM_BIAS_ACT_BF16_EXPECT(base[index]);
    }

    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_BF16_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c, bias), (int)FB_STATUS_SUCCESS,
                  GEMM_BIAS_ACT_BF16_LABEL " numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-2f), GEMM_BIAS_ACT_BF16_LABEL " numeric result");
}

static void test_gemm_bias_act_bf16_beta_path(void) {
    TEST_CASE(GEMM_BIAS_ACT_BF16_LABEL " beta accumulation");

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
    float c[4] = {2.0f, -2.0f, 2.0f, -2.0f};
    uint16_t bias[2] = {
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
    };
    float base[4] = {3.0f, -2.0f, 2.0f, -1.0f};
    float expected[4];

    for (int index = 0; index < 4; index++) {
        expected[index] = GEMM_BIAS_ACT_BF16_EXPECT(base[index]);
    }

    ASSERT_EQ_INT((int)GEMM_BIAS_ACT_BF16_CALL(2, 2, 2, 1.0f, a, b, 1.0f, c, bias), (int)FB_STATUS_SUCCESS,
                  GEMM_BIAS_ACT_BF16_LABEL " beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-2f), GEMM_BIAS_ACT_BF16_LABEL " beta result");
}

int main(void) {
    TEST_SUITE(GEMM_BIAS_ACT_BF16_LABEL "_basic");
    test_gemm_bias_act_bf16_rejects_invalid_args();
    test_gemm_bias_act_bf16_numeric();
    test_gemm_bias_act_bf16_beta_path();
    print_test_summary(GEMM_BIAS_ACT_BF16_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif