#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_conv3d_forward(const float *input, const float *weight,
                                     const float *bias, float *output,
                                     const fb_dnn_conv_desc_t *desc);

static fb_dnn_conv_desc_t make_identity_conv3d_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .depth = 2,
        .height = 2,
        .width = 2,
        .out_channels = 1,
        .kernel_d = 1,
        .kernel_h = 1,
        .kernel_w = 1,
        .pad_d = 0,
        .pad_h = 0,
        .pad_w = 0,
        .stride_d = 1,
        .stride_h = 1,
        .stride_w = 1,
        .dilation_d = 1,
        .dilation_h = 1,
        .dilation_w = 1,
        .groups = 1,
    };

    return desc;
}

static void test_fb_conv3d_forward_identity(void) {
    TEST_CASE("fb_conv3d_forward applies a 1x1x1 identity filter");

    const float input[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};
    const float weight[1] = {1.0f};
    float output[8] = {0.0f};
    fb_dnn_conv_desc_t desc = make_identity_conv3d_desc();

    fb_status_t status = fb_conv3d_forward(input, weight, NULL, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_conv3d_forward status");
    for (int index = 0; index < 8; ++index) {
        ASSERT_EQ_FLT(output[index], input[index], 1e-6f, "fb_conv3d_forward identity output");
    }
}

static void test_fb_conv3d_forward_invalid_args(void) {
    TEST_CASE("fb_conv3d_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    const float weight[1] = {1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_identity_conv3d_desc();

    ASSERT_EQ_INT((int)fb_conv3d_forward(NULL, weight, NULL, output, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv3d_forward rejects null input");
    ASSERT_EQ_INT((int)fb_conv3d_forward(input, weight, NULL, output, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv3d_forward rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_conv3d_forward basic");
    reset_test_stats();

    test_fb_conv3d_forward_identity();
    test_fb_conv3d_forward_invalid_args();

    print_test_summary("fb_conv3d_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}