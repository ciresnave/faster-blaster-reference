#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"
#include "test_common.h"

static void test_gemm_fused_scale_act_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_fused_scale_act rejects invalid arguments");

    float a[1] = {1.0F};
    float b[1] = {1.0F};
    float c[1] = {0.0F};
    float bias[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gemm_fused_scale_act(0, 1, 1, 1.0F, a, b, 0.0F, c, bias, 1.0F, 1), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_fused_scale_act zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_fused_scale_act(1, 1, 1, 1.0F, NULL, b, 0.0F, c, bias, 1.0F, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_gemm_fused_scale_act null-a status");
}

static void test_gemm_fused_scale_act_relu_numeric(void) {
    TEST_CASE("fb_gemm_fused_scale_act scales then relu");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {-2.0F, 0.0F, 0.0F, 3.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {1.0F, -1.0F};
    float expected[4] = {0.0F, 0.0F, 0.5F, 1.0F};

    ASSERT_EQ_INT((int)fb_gemm_fused_scale_act(2, 2, 2, 1.0F, a, b, 0.0F, c, bias, 0.5F, 1), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fused_scale_act relu status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_fused_scale_act relu result");
}

static void test_gemm_fused_scale_act_gelu_numeric(void) {
    TEST_CASE("fb_gemm_fused_scale_act scales then gelu");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {2.0F, 0.0F, 0.0F, 3.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {0.0F, -1.0F};
    float base[4] = {2.0F, -1.0F, 0.0F, 2.0F};
    float expected[4];

    for (int index = 0; index < 4; index++) {
        expected[index] = lpgemm_test_gelu(base[index]);
    }

    ASSERT_EQ_INT((int)fb_gemm_fused_scale_act(2, 2, 2, 1.0F, a, b, 0.0F, c, bias, 1.0F, 2), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fused_scale_act gelu status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-3F), "fb_gemm_fused_scale_act gelu result");
}

static void test_gemm_fused_scale_act_silu_numeric(void) {
    TEST_CASE("fb_gemm_fused_scale_act scales then silu");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {0.5F, 0.5F};
    float base[4] = {1.25F, 0.25F, 0.25F, 1.25F};
    float expected[4];

    for (int index = 0; index < 4; index++) {
        expected[index] = lpgemm_test_silu(base[index]);
    }

    ASSERT_EQ_INT((int)fb_gemm_fused_scale_act(2, 2, 2, 1.0F, a, b, 0.0F, c, bias, 0.5F, 3), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fused_scale_act silu status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_fused_scale_act silu result");
}

int main(void) {
    TEST_SUITE("fb_gemm_fused_scale_act_basic");
    test_gemm_fused_scale_act_rejects_invalid_args();
    test_gemm_fused_scale_act_relu_numeric();
    test_gemm_fused_scale_act_gelu_numeric();
    test_gemm_fused_scale_act_silu_numeric();
    print_test_summary("fb_gemm_fused_scale_act_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}