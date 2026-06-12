#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_sigmoid_basic(void) {
    TEST_CASE("fb_dnn_sigmoid matches standard sigmoid values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_dnn_sigmoid(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_sigmoid status");
    ASSERT_EQ_FLT(output[0], 0.5f, 1e-6f, "sigmoid elem0");
    ASSERT_EQ_FLT(output[1], 0.7310586f, 1e-6f, "sigmoid elem1");
    ASSERT_EQ_FLT(output[2], 0.2689414f, 1e-6f, "sigmoid elem2");
}

static void test_fb_dnn_sigmoid_invalid_args(void) {
    TEST_CASE("fb_dnn_sigmoid rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_sigmoid(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_sigmoid rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_sigmoid(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_sigmoid rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_sigmoid(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_sigmoid rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_sigmoid basic");
    reset_test_stats();

    test_fb_dnn_sigmoid_basic();
    test_fb_dnn_sigmoid_invalid_args();

    print_test_summary("fb_dnn_sigmoid basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}