#include "fb_dnn.h"
#include "test_common.h"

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

static void test_fb_dnn_conv_grouped_groups_one(void) {
    TEST_CASE("fb_dnn_conv_grouped with groups=1 matches plain conv");

    const float input[9] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f};
    const float weights[1] = {1.0f};
    float output[9] = {0.0f};
    fb_dnn_conv_desc_t desc = make_grouped_identity_desc();

    fb_status_t status = fb_dnn_conv_grouped(input, weights, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv_grouped status");
    for (int index = 0; index < 9; ++index) {
        ASSERT_EQ_FLT(output[index], input[index], 1e-6f, "fb_dnn_conv_grouped identity output");
    }
}

static void test_fb_dnn_conv_grouped_invalid_groups(void) {
    TEST_CASE("fb_dnn_conv_grouped rejects invalid group count");

    const float input[1] = {1.0f};
    const float weights[1] = {1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_grouped_identity_desc();

    desc.groups = 0;

    ASSERT_EQ_INT((int)fb_dnn_conv_grouped(input, weights, output, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_grouped rejects groups=0");
}

int main(void) {
    TEST_SUITE("fb_dnn_conv_grouped basic");
    reset_test_stats();

    test_fb_dnn_conv_grouped_groups_one();
    test_fb_dnn_conv_grouped_invalid_groups();

    print_test_summary("fb_dnn_conv_grouped basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}