#include "fb_dnn.h"
#include "test_common.h"

static fb_dnn_conv_desc_t make_transposed_identity_desc(void) {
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
        .groups = 1,
    };

    return desc;
}

static void test_fb_dnn_conv_transposed_identity(void) {
    TEST_CASE("fb_dnn_conv_transposed applies a 1x1 identity filter");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float weights[1] = {1.0f};
    float output[4] = {0.0f};
    fb_dnn_conv_desc_t desc = make_transposed_identity_desc();

    fb_status_t status = fb_dnn_conv_transposed(input, weights, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv_transposed status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "fb_dnn_conv_transposed elem0");
    ASSERT_EQ_FLT(output[1], 2.0f, 1e-6f, "fb_dnn_conv_transposed elem1");
    ASSERT_EQ_FLT(output[2], 3.0f, 1e-6f, "fb_dnn_conv_transposed elem2");
    ASSERT_EQ_FLT(output[3], 4.0f, 1e-6f, "fb_dnn_conv_transposed elem3");
}

static void test_fb_dnn_conv_transposed_invalid_args(void) {
    TEST_CASE("fb_dnn_conv_transposed rejects invalid arguments");

    const float input[1] = {1.0f};
    const float weights[1] = {1.0f};
    float output[1] = {0.0f};
    fb_dnn_conv_desc_t desc = make_transposed_identity_desc();

    ASSERT_EQ_INT((int)fb_dnn_conv_transposed(NULL, weights, output, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_transposed rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_conv_transposed(input, weights, output, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv_transposed rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_dnn_conv_transposed basic");
    reset_test_stats();

    test_fb_dnn_conv_transposed_identity();
    test_fb_dnn_conv_transposed_invalid_args();

    print_test_summary("fb_dnn_conv_transposed basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}