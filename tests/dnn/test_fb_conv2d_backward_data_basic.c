#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_conv2d_backward_data(const float *g, const float *w,
                                           float *di, const fb_dnn_conv_desc_t *d);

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

static void test_fb_conv2d_backward_data_scales_by_filter(void) {
    TEST_CASE("fb_conv2d_backward_data computes the input gradient for a 1x1 filter");

    const float grad_out[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float weights[1] = {2.0f};
    const float expected[4] = {2.0f, 4.0f, 6.0f, 8.0f};
    float grad_input[4] = {0.0f};
    fb_dnn_conv_desc_t desc = make_backward_desc();

    fb_status_t status = fb_conv2d_backward_data(grad_out, weights, grad_input, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_conv2d_backward_data status");
    for (int index = 0; index < 4; ++index) {
        ASSERT_EQ_FLT(grad_input[index], expected[index], 1e-6f, "fb_conv2d_backward_data output");
    }
}

static void test_fb_conv2d_backward_data_invalid_args(void) {
    TEST_CASE("fb_conv2d_backward_data rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    const float weights[1] = {1.0f};
    float grad_input[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_backward_desc();

    ASSERT_EQ_INT((int)fb_conv2d_backward_data(NULL, weights, grad_input, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_backward_data rejects null grad_out");
    ASSERT_EQ_INT((int)fb_conv2d_backward_data(grad_out, weights, grad_input, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_backward_data rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_conv2d_backward_data basic");
    reset_test_stats();

    test_fb_conv2d_backward_data_scales_by_filter();
    test_fb_conv2d_backward_data_invalid_args();

    print_test_summary("fb_conv2d_backward_data basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}