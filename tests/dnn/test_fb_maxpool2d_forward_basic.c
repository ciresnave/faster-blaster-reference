#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_maxpool2d_forward(const float *input, float *output,
                                        const fb_dnn_pool_desc_t *d);

static void test_fb_maxpool2d_forward_negative_values(void) {
    TEST_CASE("fb_maxpool2d_forward selects the largest value even when all inputs are negative");

    const float input[4] = {-4.0F, -3.0F, -2.0F, -1.0F};
    float output[1] = {0.0F};
    fb_dnn_pool_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 2,
        .width = 2,
        .kernel_h = 2,
        .kernel_w = 2,
        .stride_h = 1,
        .stride_w = 1,
        .pad_h = 0,
        .pad_w = 0
    };

    fb_status_t status = fb_maxpool2d_forward(input, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_maxpool2d_forward status");
    ASSERT_EQ_FLT(output[0], -1.0F, 1e-6F, "maxpool negative window");
}

static void test_fb_maxpool2d_forward_padding_edges(void) {
    TEST_CASE("fb_maxpool2d_forward ignores padded-out positions when pooling partial windows");

    const float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[9] = {0.0F};
    fb_dnn_pool_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 2,
        .width = 2,
        .kernel_h = 2,
        .kernel_w = 2,
        .stride_h = 1,
        .stride_w = 1,
        .pad_h = 1,
        .pad_w = 1
    };

    fb_status_t status = fb_maxpool2d_forward(input, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_maxpool2d_forward padded status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "maxpool top-left partial window");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "maxpool top-middle partial window");
    ASSERT_EQ_FLT(output[4], 4.0F, 1e-6F, "maxpool center full window");
    ASSERT_EQ_FLT(output[8], 4.0F, 1e-6F, "maxpool bottom-right partial window");
}

static void test_fb_maxpool2d_forward_invalid_args(void) {
    TEST_CASE("fb_maxpool2d_forward rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};
    fb_dnn_pool_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 1,
        .width = 1,
        .kernel_h = 1,
        .kernel_w = 1,
        .stride_h = 1,
        .stride_w = 1,
        .pad_h = 0,
        .pad_w = 0
    };

    ASSERT_EQ_INT((int)fb_maxpool2d_forward(NULL, output, &desc), (int)FB_STATUS_INVALID_ARG,
                  "maxpool rejects null input");
    ASSERT_EQ_INT((int)fb_maxpool2d_forward(input, NULL, &desc), (int)FB_STATUS_INVALID_ARG,
                  "maxpool rejects null output");
    ASSERT_EQ_INT((int)fb_maxpool2d_forward(input, output, NULL), (int)FB_STATUS_INVALID_ARG,
                  "maxpool rejects null descriptor");
}

int main(void) {
    TEST_SUITE("fb_maxpool2d_forward basic");
    reset_test_stats();

    test_fb_maxpool2d_forward_negative_values();
    test_fb_maxpool2d_forward_padding_edges();
    test_fb_maxpool2d_forward_invalid_args();

    print_test_summary("fb_maxpool2d_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
