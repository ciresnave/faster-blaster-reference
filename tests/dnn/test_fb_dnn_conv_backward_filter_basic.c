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

static void test_fb_dnn_conv_backward_filter_accumulates_weight_gradient(void) {
    TEST_CASE("fb_dnn_conv_backward_filter computes the 1x1 filter gradient");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float grad_out[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float grad_weights[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_backward_desc();

    fb_status_t status = fb_dnn_conv_backward_filter(input, grad_out, grad_weights, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv_backward_filter status");
    ASSERT_EQ_FLT(grad_weights[0], 30.0f, 1e-6f, "fb_dnn_conv_backward_filter output");
}

static void test_fb_dnn_conv_backward_filter_invalid_args(void) {
    TEST_CASE("fb_dnn_conv_backward_filter rejects invalid arguments");

    const float input[1] = {1.0f};
    const float grad_out[1] = {1.0f};
    float grad_weights[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_backward_desc();

    ASSERT_EQ_INT((int)fb_dnn_conv_backward_filter(NULL, grad_out, grad_weights, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_backward_filter rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_conv_backward_filter(input, grad_out, grad_weights, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_backward_filter rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_dnn_conv_backward_filter basic");
    reset_test_stats();

    test_fb_dnn_conv_backward_filter_accumulates_weight_gradient();
    test_fb_dnn_conv_backward_filter_invalid_args();

    print_test_summary("fb_dnn_conv_backward_filter basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}