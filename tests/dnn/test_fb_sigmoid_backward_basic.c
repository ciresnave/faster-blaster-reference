#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_sigmoid_backward_basic(void) {
    TEST_CASE("fb_sigmoid_backward uses y * (1 - y) for the local derivative");

    const float grad_out[3] = {1.0f, 2.0f, 3.0f};
    const float sigmoid_y[3] = {0.5f, 0.25f, 0.75f};
    float grad_in[3] = {0.0f};

    fb_status_t status = fb_sigmoid_backward(3, grad_out, sigmoid_y, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sigmoid_backward status");
    ASSERT_EQ_FLT(grad_in[0], 0.25f, 1e-6f, "sigmoid backward elem0");
    ASSERT_EQ_FLT(grad_in[1], 0.375f, 1e-6f, "sigmoid backward elem1");
    ASSERT_EQ_FLT(grad_in[2], 0.5625f, 1e-6f, "sigmoid backward elem2");
}

static void test_fb_sigmoid_backward_saturation(void) {
    TEST_CASE("fb_sigmoid_backward vanishes at saturated outputs");

    const float grad_out[2] = {1.0f, 1.0f};
    const float sigmoid_y[2] = {0.0f, 1.0f};
    float grad_in[2] = {1.0f, 1.0f};

    fb_status_t status = fb_sigmoid_backward(2, grad_out, sigmoid_y, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sigmoid_backward saturation status");
    ASSERT_EQ_FLT(grad_in[0], 0.0f, 1e-6f, "sigmoid backward saturation elem0");
    ASSERT_EQ_FLT(grad_in[1], 0.0f, 1e-6f, "sigmoid backward saturation elem1");
}

static void test_fb_sigmoid_backward_invalid_args(void) {
    TEST_CASE("fb_sigmoid_backward rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    const float sigmoid_y[1] = {0.5f};
    float grad_in[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_sigmoid_backward(1, NULL, sigmoid_y, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_sigmoid_backward(1, grad_out, NULL, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid backward rejects null y");
    ASSERT_EQ_INT((int)fb_sigmoid_backward(1, grad_out, sigmoid_y, NULL), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid backward rejects null output");
    ASSERT_EQ_INT((int)fb_sigmoid_backward(0, grad_out, sigmoid_y, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "sigmoid backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_sigmoid_backward basic");
    reset_test_stats();

    test_fb_sigmoid_backward_basic();
    test_fb_sigmoid_backward_saturation();
    test_fb_sigmoid_backward_invalid_args();

    print_test_summary("fb_sigmoid_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}