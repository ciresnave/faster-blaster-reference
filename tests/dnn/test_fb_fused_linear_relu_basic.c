#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_fused_linear_relu(const float *input, const float *weight,
                                        const float *bias, float *output,
                                        int batch, int in_features, int out_features);

static void test_fb_fused_linear_relu_basic(void) {
    TEST_CASE("fb_fused_linear_relu applies affine transform followed by ReLU");

    const float input[4] = {1.0F, 2.0F, -1.0F, 3.0F};
    const float weight[4] = {1.0F, 1.0F, -1.0F, 0.5F};
    const float bias[2] = {-1.0F, 0.5F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_fused_linear_relu(input, weight, bias, output, 2, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fused_linear_relu status");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-6F, "fused linear relu batch0 out0");
    ASSERT_EQ_FLT(output[1], 0.5F, 1e-6F, "fused linear relu batch0 out1");
    ASSERT_EQ_FLT(output[2], 1.0F, 1e-6F, "fused linear relu batch1 out0");
    ASSERT_EQ_FLT(output[3], 3.0F, 1e-6F, "fused linear relu batch1 out1");
}

static void test_fb_fused_linear_relu_without_bias(void) {
    TEST_CASE("fb_fused_linear_relu supports a null bias pointer");

    const float input[2] = {-2.0F, 1.0F};
    const float weight[2] = {1.0F, 1.0F};
    float output[1] = {1.0F};

    fb_status_t status = fb_fused_linear_relu(input, weight, NULL, output, 1, 2, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fused_linear_relu null-bias status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fused linear relu null-bias result");
}

static void test_fb_fused_linear_relu_invalid_args(void) {
    TEST_CASE("fb_fused_linear_relu rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weight[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_fused_linear_relu(NULL, weight, NULL, output, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fused linear relu rejects null input");
    ASSERT_EQ_INT((int)fb_fused_linear_relu(input, NULL, NULL, output, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fused linear relu rejects null weight");
    ASSERT_EQ_INT((int)fb_fused_linear_relu(input, weight, NULL, NULL, 1, 1, 1),
                  (int)FB_STATUS_INVALID_ARG, "fused linear relu rejects null output");
}

int main(void) {
    TEST_SUITE("fb_fused_linear_relu basic");
    reset_test_stats();

    test_fb_fused_linear_relu_basic();
    test_fb_fused_linear_relu_without_bias();
    test_fb_fused_linear_relu_invalid_args();

    print_test_summary("fb_fused_linear_relu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
