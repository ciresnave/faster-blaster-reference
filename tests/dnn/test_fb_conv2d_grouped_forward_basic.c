#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_conv2d_grouped_forward(const float *input, const float *weight,
                                             const float *bias, float *output,
                                             const fb_dnn_conv_desc_t *desc);

static fb_dnn_conv_desc_t make_grouped_identity_desc(void) {
    fb_dnn_conv_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 3,
        .width = 3,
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

static void test_fb_conv2d_grouped_forward_groups_one(void) {
    TEST_CASE("fb_conv2d_grouped_forward with groups=1 matches plain conv");

    const float input[9] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f};
    const float weight[1] = {1.0f};
    float output[9] = {0.0f};
    fb_dnn_conv_desc_t desc = make_grouped_identity_desc();

    fb_status_t status = fb_conv2d_grouped_forward(input, weight, NULL, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_conv2d_grouped_forward status");
    for (int index = 0; index < 9; ++index) {
        ASSERT_EQ_FLT(output[index], input[index], 1e-6f, "grouped conv identity output");
    }
}

static void test_fb_conv2d_grouped_forward_invalid_groups(void) {
    TEST_CASE("fb_conv2d_grouped_forward rejects invalid group count");

    const float input[1] = {1.0f};
    const float weight[1] = {1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_grouped_identity_desc();

    desc.groups = 0;

    ASSERT_EQ_INT((int)fb_conv2d_grouped_forward(input, weight, NULL, output, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_grouped_forward rejects groups=0");
}

int main(void) {
    TEST_SUITE("fb_conv2d_grouped_forward basic");
    reset_test_stats();

    test_fb_conv2d_grouped_forward_groups_one();
    test_fb_conv2d_grouped_forward_invalid_groups();

    print_test_summary("fb_conv2d_grouped_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}