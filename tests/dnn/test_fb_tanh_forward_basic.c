#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_tanh_forward(int n, const float *x, float *y);

static void test_fb_tanh_forward_basic(void) {
    TEST_CASE("fb_tanh_forward matches standard tanh values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_tanh_forward(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_tanh_forward status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "tanh elem0");
    ASSERT_EQ_FLT(output[1], 0.7615942f, 1e-6f, "tanh elem1");
    ASSERT_EQ_FLT(output[2], -0.7615942f, 1e-6f, "tanh elem2");
}

static void test_fb_tanh_forward_saturation(void) {
    TEST_CASE("fb_tanh_forward saturates for large magnitudes");

    const float input[2] = {10.0f, -10.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_tanh_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_tanh_forward saturation status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "tanh positive saturation");
    ASSERT_EQ_FLT(output[1], -1.0f, 1e-6f, "tanh negative saturation");
}

static void test_fb_tanh_forward_invalid_args(void) {
    TEST_CASE("fb_tanh_forward rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_tanh_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "tanh rejects null input");
    ASSERT_EQ_INT((int)fb_tanh_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "tanh rejects null output");
    ASSERT_EQ_INT((int)fb_tanh_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "tanh rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_tanh_forward basic");
    reset_test_stats();

    test_fb_tanh_forward_basic();
    test_fb_tanh_forward_saturation();
    test_fb_tanh_forward_invalid_args();

    print_test_summary("fb_tanh_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
