#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

extern fb_status_t fb_fused_linear_gelu(const float *input, const float *weight,
                                        const float *bias, float *output,
                                        int batch, int in_features, int out_features);

static float expected_gelu(float x) {
    return 0.5F * x * (1.0F + erff(x * 0.70710678F));
}

static void test_fb_fused_linear_gelu_basic(void) {
    TEST_CASE("fb_fused_linear_gelu applies affine transform followed by GELU");

    const float input[4] = {1.0F, 2.0F, -1.0F, 3.0F};
    const float weight[4] = {1.0F, 1.0F, -1.0F, 0.5F};
    const float bias[2] = {-1.0F, 0.5F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_fused_linear_gelu(input, weight, bias, output, 2, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fused_linear_gelu status");
    ASSERT_EQ_FLT(output[0], expected_gelu(2.0F), 1e-6F, "fused linear gelu batch0 out0");
    ASSERT_EQ_FLT(output[1], expected_gelu(0.5F), 1e-6F, "fused linear gelu batch0 out1");
    ASSERT_EQ_FLT(output[2], expected_gelu(1.0F), 1e-6F, "fused linear gelu batch1 out0");
    ASSERT_EQ_FLT(output[3], expected_gelu(3.0F), 1e-6F, "fused linear gelu batch1 out1");
}

static void test_fb_fused_linear_gelu_without_bias(void) {
    TEST_CASE("fb_fused_linear_gelu supports a null bias pointer");

    const float input[2] = {1.0F, 1.0F};
    const float weight[2] = {1.0F, 1.0F};
    float output[1] = {0.0F};

    fb_status_t status = fb_fused_linear_gelu(input, weight, NULL, output, 1, 2, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fused_linear_gelu null-bias status");
    ASSERT_EQ_FLT(output[0], expected_gelu(2.0F), 1e-6F, "fused linear gelu null-bias result");
}

static void test_fb_fused_linear_gelu_invalid_args(void) {
    TEST_CASE("fb_fused_linear_gelu rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weight[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_fused_linear_gelu(NULL, weight, NULL, output, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fused linear gelu rejects null input");
    ASSERT_EQ_INT((int)fb_fused_linear_gelu(input, NULL, NULL, output, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fused linear gelu rejects null weight");
    ASSERT_EQ_INT((int)fb_fused_linear_gelu(input, weight, NULL, NULL, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fused linear gelu rejects null output");
}

int main(void) {
    TEST_SUITE("fb_fused_linear_gelu basic");
    reset_test_stats();

    test_fb_fused_linear_gelu_basic();
    test_fb_fused_linear_gelu_without_bias();
    test_fb_fused_linear_gelu_invalid_args();

    print_test_summary("fb_fused_linear_gelu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
