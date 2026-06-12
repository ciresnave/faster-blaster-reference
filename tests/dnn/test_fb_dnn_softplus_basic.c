#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_softplus_basic(void) {
    TEST_CASE("fb_dnn_softplus matches standard softplus values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_dnn_softplus(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_softplus status");
    ASSERT_EQ_FLT(output[0], 0.6931472f, 1e-6f, "softplus elem0");
    ASSERT_EQ_FLT(output[1], 1.3132616f, 1e-6f, "softplus elem1");
    ASSERT_EQ_FLT(output[2], 0.3132617f, 1e-6f, "softplus elem2");
}

static void test_fb_dnn_softplus_invalid_args(void) {
    TEST_CASE("fb_dnn_softplus rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_softplus(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_softplus rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_softplus(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_softplus rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_softplus(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_softplus rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_softplus basic");
    reset_test_stats();

    test_fb_dnn_softplus_basic();
    test_fb_dnn_softplus_invalid_args();

    print_test_summary("fb_dnn_softplus basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}