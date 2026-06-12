#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_tanh_backward_basic(void) {
    TEST_CASE("fb_tanh_backward uses 1 - y^2 for the local derivative");

    const float grad_out[3] = {1.0f, 2.0f, 3.0f};
    const float tanh_y[3] = {0.0f, 0.5f, -0.5f};
    float grad_in[3] = {0.0f};

    fb_status_t status = fb_tanh_backward(3, grad_out, tanh_y, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_tanh_backward status");
    ASSERT_EQ_FLT(grad_in[0], 1.0f, 1e-6f, "tanh backward elem0");
    ASSERT_EQ_FLT(grad_in[1], 1.5f, 1e-6f, "tanh backward elem1");
    ASSERT_EQ_FLT(grad_in[2], 2.25f, 1e-6f, "tanh backward elem2");
}

static void test_fb_tanh_backward_saturation(void) {
    TEST_CASE("fb_tanh_backward vanishes at saturated outputs");

    const float grad_out[2] = {1.0f, 1.0f};
    const float tanh_y[2] = {1.0f, -1.0f};
    float grad_in[2] = {1.0f, 1.0f};

    fb_status_t status = fb_tanh_backward(2, grad_out, tanh_y, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_tanh_backward saturation status");
    ASSERT_EQ_FLT(grad_in[0], 0.0f, 1e-6f, "tanh backward saturation elem0");
    ASSERT_EQ_FLT(grad_in[1], 0.0f, 1e-6f, "tanh backward saturation elem1");
}

static void test_fb_tanh_backward_invalid_args(void) {
    TEST_CASE("fb_tanh_backward rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    const float tanh_y[1] = {0.0f};
    float grad_in[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_tanh_backward(1, NULL, tanh_y, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "tanh backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_tanh_backward(1, grad_out, NULL, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "tanh backward rejects null y");
    ASSERT_EQ_INT((int)fb_tanh_backward(1, grad_out, tanh_y, NULL), (int)FB_STATUS_INVALID_ARG,
                  "tanh backward rejects null output");
    ASSERT_EQ_INT((int)fb_tanh_backward(0, grad_out, tanh_y, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "tanh backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_tanh_backward basic");
    reset_test_stats();

    test_fb_tanh_backward_basic();
    test_fb_tanh_backward_saturation();
    test_fb_tanh_backward_invalid_args();

    print_test_summary("fb_tanh_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}