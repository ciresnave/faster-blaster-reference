#include "fb_dnn.h"
#include "test_common.h"

static fb_dnn_pool_desc_t make_pool_desc(int pad_h, int pad_w) {
    fb_dnn_pool_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 2,
        .width = 2,
        .kernel_h = 2,
        .kernel_w = 2,
        .pad_h = pad_h,
        .pad_w = pad_w,
        .stride_h = 1,
        .stride_w = 1
    };

    return desc;
}

static void test_fb_dnn_maxpool_forward_negative_values(void) {
    TEST_CASE("fb_dnn_maxpool_forward selects the largest value in a window");

    const float input[4] = {-4.0F, -3.0F, -2.0F, -1.0F};
    int indices[1] = {-1};
    float output[1] = {0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc(0, 0);

    fb_status_t status = fb_dnn_maxpool_forward(input, output, indices, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_maxpool_forward status");
    ASSERT_EQ_FLT(output[0], -1.0F, 1e-6F, "fb_dnn_maxpool_forward max value");
}

static void test_fb_dnn_maxpool_forward_padding_edges(void) {
    TEST_CASE("fb_dnn_maxpool_forward ignores padded-out positions");

    const float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[9] = {0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc(1, 1);

    fb_status_t status = fb_dnn_maxpool_forward(input, output, NULL, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_maxpool_forward padded status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "maxpool top-left partial window");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "maxpool top-middle partial window");
    ASSERT_EQ_FLT(output[4], 4.0F, 1e-6F, "maxpool center full window");
    ASSERT_EQ_FLT(output[8], 4.0F, 1e-6F, "maxpool bottom-right partial window");
}

static void test_fb_dnn_maxpool_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_maxpool_forward rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc(0, 0);

    ASSERT_EQ_INT((int)fb_dnn_maxpool_forward(NULL, output, NULL, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_maxpool_forward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_maxpool_forward(input, NULL, NULL, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_maxpool_forward rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_maxpool_forward(input, output, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_maxpool_forward rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_dnn_maxpool_forward basic");
    reset_test_stats();

    test_fb_dnn_maxpool_forward_negative_values();
    test_fb_dnn_maxpool_forward_padding_edges();
    test_fb_dnn_maxpool_forward_invalid_args();

    print_test_summary("fb_dnn_maxpool_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}