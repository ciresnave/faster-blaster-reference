#include "fb_dnn.h"
#include "test_common.h"

static fb_dnn_conv_desc_t make_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 2,
        .channels = 1,
        .height = 1,
        .width = 1,
        .out_channels = 1,
        .kernel_h = 1,
        .kernel_w = 1,
        .pad_h = 0,
        .pad_w = 0,
        .stride_h = 1,
        .stride_w = 1,
        .dilation_h = 1,
        .dilation_w = 1,
        .groups = 1
    };

    return desc;
}

static void test_fb_fused_conv_batchnorm_relu_applies_norm_then_relu(void) {
    TEST_SUITE("fb_fused_conv_batchnorm_relu basic");
    TEST_CASE("fb_fused_conv_batchnorm_relu applies batchnorm then ReLU");

    const float input[2] = {-2.0F, 2.0F};
    const float weights[1] = {1.0F};
    const float gamma[1] = {2.0F};
    const float beta_norm[1] = {1.0F};
    const float mean[1] = {0.0F};
    const float var[1] = {1.0F};
    float output[2] = {0.0F, 0.0F};
    fb_dnn_conv_desc_t desc = make_desc();

    ASSERT_EQ_INT((int)fb_fused_conv_batchnorm_relu(input, weights, NULL, gamma, beta_norm, mean, var, output,
                                                    &desc, 1e-5F),
                  (int)FB_STATUS_SUCCESS, "fb_fused_conv_batchnorm_relu status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-5F, "fb_fused_conv_batchnorm_relu first output");
    ASSERT_EQ_FLT(output[1], 4.99998F, 1e-4F, "fb_fused_conv_batchnorm_relu second output");
}

static void test_fb_fused_conv_batchnorm_relu_invalid_args(void) {
    TEST_CASE("fb_fused_conv_batchnorm_relu rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weights[1] = {1.0F};
    const float gamma[1] = {1.0F};
    const float beta_norm[1] = {0.0F};
    const float mean[1] = {0.0F};
    const float var[1] = {1.0F};
    float output[1] = {0.0F};
    fb_dnn_conv_desc_t desc = make_desc();

    ASSERT_EQ_INT((int)fb_fused_conv_batchnorm_relu(NULL, weights, NULL, gamma, beta_norm, mean, var, output,
                                                    &desc, 1e-5F),
                  (int)FB_STATUS_INVALID_ARG, "fb_fused_conv_batchnorm_relu rejects null input");
    ASSERT_EQ_INT((int)fb_fused_conv_batchnorm_relu(input, weights, NULL, gamma, beta_norm, mean, var, NULL,
                                                    &desc, 1e-5F),
                  (int)FB_STATUS_INVALID_ARG, "fb_fused_conv_batchnorm_relu rejects null output");
    ASSERT_EQ_INT((int)fb_fused_conv_batchnorm_relu(input, weights, NULL, gamma, beta_norm, mean, var, output,
                                                    NULL, 1e-5F),
                  (int)FB_STATUS_INVALID_ARG, "fb_fused_conv_batchnorm_relu rejects null descriptor");
}

int main(void) {
    reset_test_stats();
    test_fb_fused_conv_batchnorm_relu_applies_norm_then_relu();
    test_fb_fused_conv_batchnorm_relu_invalid_args();
    print_test_summary("fb_fused_conv_batchnorm_relu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}