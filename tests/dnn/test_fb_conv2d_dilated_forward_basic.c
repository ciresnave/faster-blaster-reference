#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_conv2d_dilated_forward(const float *input, const float *weight,
                                             const float *bias, float *output,
                                             const fb_dnn_conv_desc_t *desc);

static fb_dnn_conv_desc_t make_dilated_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 3,
        .width = 3,
        .out_channels = 1,
        .kernel_h = 2,
        .kernel_w = 2,
        .pad_h = 0,
        .pad_w = 0,
        .stride_h = 1,
        .stride_w = 1,
        .dilation_h = 2,
        .dilation_w = 2,
        .groups = 1,
    };

    return desc;
}

static void test_fb_conv2d_dilated_forward_samples_dilated_positions(void) {
    TEST_CASE("fb_conv2d_dilated_forward uses the dilation spacing in the kernel");

    const float input[9] = {1.0f, 2.0f, 3.0f,
                            4.0f, 5.0f, 6.0f,
                            7.0f, 8.0f, 9.0f};
    const float weight[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_dilated_desc();

    fb_status_t status = fb_conv2d_dilated_forward(input, weight, NULL, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_conv2d_dilated_forward status");
    ASSERT_EQ_FLT(output[0], 20.0f, 1e-6f, "fb_conv2d_dilated_forward output");
}

static void test_fb_conv2d_dilated_forward_invalid_args(void) {
    TEST_CASE("fb_conv2d_dilated_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    const float weight[1] = {1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_dilated_desc();

    ASSERT_EQ_INT((int)fb_conv2d_dilated_forward(NULL, weight, NULL, output, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_dilated_forward rejects null input");
    ASSERT_EQ_INT((int)fb_conv2d_dilated_forward(input, weight, NULL, output, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_dilated_forward rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_conv2d_dilated_forward basic");
    reset_test_stats();

    test_fb_conv2d_dilated_forward_samples_dilated_positions();
    test_fb_conv2d_dilated_forward_invalid_args();

    print_test_summary("fb_conv2d_dilated_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}