#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_fused_residual_block(const float *input, const float *weight1,
                                           const float *weight2, float *output,
                                           const fb_dnn_conv_desc_t *d);

static fb_dnn_conv_desc_t make_identity_conv_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .out_channels = 1,
        .height = 1,
        .width = 2,
        .kernel_h = 1,
        .kernel_w = 1,
        .stride_h = 1,
        .stride_w = 1,
        .dilation_h = 1,
        .dilation_w = 1,
        .pad_h = 0,
        .pad_w = 0
    };
    return desc;
}

static void test_fb_fused_residual_block_basic(void) {
    TEST_CASE("fb_fused_residual_block applies two convolutions, adds the residual, then applies ReLU");

    const float input[2] = {-1.0F, 2.0F};
    const float weight1[1] = {1.0F};
    const float weight2[1] = {1.0F};
    float output[2] = {0.0F, 0.0F};
    fb_dnn_conv_desc_t desc = make_identity_conv_desc();

    fb_status_t status = fb_fused_residual_block(input, weight1, weight2, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fused_residual_block status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fused residual block elem0");
    ASSERT_EQ_FLT(output[1], 4.0F, 1e-6F, "fused residual block elem1");
}

static void test_fb_fused_residual_block_zero_weights(void) {
    TEST_CASE("fb_fused_residual_block reduces to ReLU of the residual path when weights are zero");

    const float input[2] = {-3.0F, 2.0F};
    const float weight1[1] = {0.0F};
    const float weight2[1] = {0.0F};
    float output[2] = {0.0F, 0.0F};
    fb_dnn_conv_desc_t desc = make_identity_conv_desc();

    fb_status_t status = fb_fused_residual_block(input, weight1, weight2, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fused_residual_block zero-weight status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fused residual zero-weight elem0");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "fused residual zero-weight elem1");
}

static void test_fb_fused_residual_block_invalid_args(void) {
    TEST_CASE("fb_fused_residual_block rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weight[1] = {1.0F};
    float output[1] = {0.0F};
    fb_dnn_conv_desc_t desc = make_identity_conv_desc();

    ASSERT_EQ_INT((int)fb_fused_residual_block(NULL, weight, weight, output, &desc),
                  (int)FB_STATUS_INVALID_ARG, "fused residual rejects null input");
    ASSERT_EQ_INT((int)fb_fused_residual_block(input, NULL, weight, output, &desc),
                  (int)FB_STATUS_INVALID_ARG, "fused residual rejects null weight1");
    ASSERT_EQ_INT((int)fb_fused_residual_block(input, weight, NULL, output, &desc),
                  (int)FB_STATUS_INVALID_ARG, "fused residual rejects null weight2");
    ASSERT_EQ_INT((int)fb_fused_residual_block(input, weight, weight, NULL, &desc),
                  (int)FB_STATUS_INVALID_ARG, "fused residual rejects null output");
    ASSERT_EQ_INT((int)fb_fused_residual_block(input, weight, weight, output, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fused residual rejects null descriptor");
}

int main(void) {
    TEST_SUITE("fb_fused_residual_block basic");
    reset_test_stats();

    test_fb_fused_residual_block_basic();
    test_fb_fused_residual_block_zero_weights();
    test_fb_fused_residual_block_invalid_args();

    print_test_summary("fb_fused_residual_block basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
