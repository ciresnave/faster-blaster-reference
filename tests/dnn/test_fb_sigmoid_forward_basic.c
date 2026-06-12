#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_sigmoid_forward(int n, const float *x, float *y);

static void test_fb_sigmoid_forward_basic(void) {
    TEST_CASE("fb_sigmoid_forward matches standard sigmoid values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_sigmoid_forward(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sigmoid_forward status");
    ASSERT_EQ_FLT(output[0], 0.5f, 1e-6f, "sigmoid elem0");
    ASSERT_EQ_FLT(output[1], 0.7310586f, 1e-6f, "sigmoid elem1");
    ASSERT_EQ_FLT(output[2], 0.2689414f, 1e-6f, "sigmoid elem2");
}

static void test_fb_sigmoid_forward_saturation(void) {
    TEST_CASE("fb_sigmoid_forward saturates for large magnitudes");

    const float input[2] = {100.0f, -100.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_sigmoid_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sigmoid_forward saturation status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "sigmoid positive saturation");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "sigmoid negative saturation");
}

static void test_fb_sigmoid_forward_invalid_args(void) {
    TEST_CASE("fb_sigmoid_forward rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_sigmoid_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid rejects null input");
    ASSERT_EQ_INT((int)fb_sigmoid_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid rejects null output");
    ASSERT_EQ_INT((int)fb_sigmoid_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_sigmoid_forward basic");
    reset_test_stats();

    test_fb_sigmoid_forward_basic();
    test_fb_sigmoid_forward_saturation();
    test_fb_sigmoid_forward_invalid_args();

    print_test_summary("fb_sigmoid_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
