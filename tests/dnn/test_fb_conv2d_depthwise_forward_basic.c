#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_conv2d_depthwise_forward(const float *input, const float *weight,
                                               const float *bias, float *output,
                                               const fb_dnn_conv_desc_t *desc);

static fb_dnn_conv_desc_t make_depthwise_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 2,
        .height = 2,
        .width = 2,
        .out_channels = 2,
        .kernel_h = 1,
        .kernel_w = 1,
        .pad_h = 0,
        .pad_w = 0,
        .stride_h = 1,
        .stride_w = 1,
        .dilation_h = 1,
        .dilation_w = 1,
        .groups = 1,
    };

    return desc;
}

static void test_fb_conv2d_depthwise_forward_channelwise_scaling(void) {
    TEST_CASE("fb_conv2d_depthwise_forward applies one filter per channel");

    const float input[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};
    const float weight[2] = {1.0f, 2.0f};
    const float expected[8] = {1.0f, 2.0f, 3.0f, 4.0f, 10.0f, 12.0f, 14.0f, 16.0f};
    float output[8] = {0.0f};
    fb_dnn_conv_desc_t desc = make_depthwise_desc();

    fb_status_t status = fb_conv2d_depthwise_forward(input, weight, NULL, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_conv2d_depthwise_forward status");
    for (int index = 0; index < 8; ++index) {
        ASSERT_EQ_FLT(output[index], expected[index], 1e-6f, "fb_conv2d_depthwise_forward output");
    }
}

static void test_fb_conv2d_depthwise_forward_invalid_args(void) {
    TEST_CASE("fb_conv2d_depthwise_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    const float weight[1] = {1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_depthwise_desc();

    ASSERT_EQ_INT((int)fb_conv2d_depthwise_forward(NULL, weight, NULL, output, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_depthwise_forward rejects null input");
    ASSERT_EQ_INT((int)fb_conv2d_depthwise_forward(input, weight, NULL, NULL, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_depthwise_forward rejects null output");
}

int main(void) {
    TEST_SUITE("fb_conv2d_depthwise_forward basic");
    reset_test_stats();

    test_fb_conv2d_depthwise_forward_channelwise_scaling();
    test_fb_conv2d_depthwise_forward_invalid_args();

    print_test_summary("fb_conv2d_depthwise_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}