#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_relu_basic(void) {
    TEST_CASE("fb_dnn_relu clamps negative values to zero");

    const float input[4] = {-2.0f, -0.5f, 0.0f, 3.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_dnn_relu(4, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_relu status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "relu elem0");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "relu elem1");
    ASSERT_EQ_FLT(output[2], 0.0f, 1e-6f, "relu elem2");
    ASSERT_EQ_FLT(output[3], 3.0f, 1e-6f, "relu elem3");
}

static void test_fb_dnn_relu_invalid_args(void) {
    TEST_CASE("fb_dnn_relu rejects invalid arguments");

    const float input[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_relu(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_relu(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_relu(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_relu rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_relu basic");
    reset_test_stats();

    test_fb_dnn_relu_basic();
    test_fb_dnn_relu_invalid_args();

    print_test_summary("fb_dnn_relu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}