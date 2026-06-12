#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_avgpool2d_forward(const float *input, float *output,
                                        const fb_dnn_pool_desc_t *d);

static void test_fb_avgpool2d_forward_basic(void) {
    TEST_CASE("fb_avgpool2d_forward averages the values in a full window");

    const float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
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

    fb_status_t status = fb_avgpool2d_forward(input, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_avgpool2d_forward status");
    ASSERT_EQ_FLT(output[0], 2.5F, 1e-6F, "avgpool full window");
}

static void test_fb_avgpool2d_forward_partial_windows(void) {
    TEST_CASE("fb_avgpool2d_forward divides only by the count of valid elements");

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

    fb_status_t status = fb_avgpool2d_forward(input, output, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_avgpool2d_forward partial-window status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "avgpool top-left partial window");
    ASSERT_EQ_FLT(output[1], 1.5F, 1e-6F, "avgpool top-middle partial window");
    ASSERT_EQ_FLT(output[4], 2.5F, 1e-6F, "avgpool center full window");
    ASSERT_EQ_FLT(output[8], 4.0F, 1e-6F, "avgpool bottom-right partial window");
}

static void test_fb_avgpool2d_forward_invalid_args(void) {
    TEST_CASE("fb_avgpool2d_forward rejects invalid arguments");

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

    ASSERT_EQ_INT((int)fb_avgpool2d_forward(NULL, output, &desc), (int)FB_STATUS_INVALID_ARG,
                  "avgpool rejects null input");
    ASSERT_EQ_INT((int)fb_avgpool2d_forward(input, NULL, &desc), (int)FB_STATUS_INVALID_ARG,
                  "avgpool rejects null output");
    ASSERT_EQ_INT((int)fb_avgpool2d_forward(input, output, NULL), (int)FB_STATUS_INVALID_ARG,
                  "avgpool rejects null descriptor");
}

int main(void) {
    TEST_SUITE("fb_avgpool2d_forward basic");
    reset_test_stats();

    test_fb_avgpool2d_forward_basic();
    test_fb_avgpool2d_forward_partial_windows();
    test_fb_avgpool2d_forward_invalid_args();

    print_test_summary("fb_avgpool2d_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
