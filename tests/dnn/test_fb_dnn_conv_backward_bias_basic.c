#include "fb_dnn.h"
#include "test_common.h"

static fb_dnn_conv_desc_t make_backward_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 2,
        .width = 2,
        .out_channels = 1,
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

static void test_fb_dnn_conv_backward_bias_accumulates_output_gradient(void) {
    TEST_CASE("fb_dnn_conv_backward_bias sums the output gradient over spatial positions");

    const float grad_out[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float grad_bias[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_backward_desc();

    fb_status_t status = fb_dnn_conv_backward_bias(grad_out, grad_bias, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv_backward_bias status");
    ASSERT_EQ_FLT(grad_bias[0], 10.0f, 1e-6f, "fb_dnn_conv_backward_bias output");
}

static void test_fb_dnn_conv_backward_bias_invalid_args(void) {
    TEST_CASE("fb_dnn_conv_backward_bias rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    float grad_bias[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_backward_desc();

    ASSERT_EQ_INT((int)fb_dnn_conv_backward_bias(NULL, grad_bias, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_backward_bias rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_conv_backward_bias(grad_out, grad_bias, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_backward_bias rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_dnn_conv_backward_bias basic");
    reset_test_stats();

    test_fb_dnn_conv_backward_bias_accumulates_output_gradient();
    test_fb_dnn_conv_backward_bias_invalid_args();

    print_test_summary("fb_dnn_conv_backward_bias basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}