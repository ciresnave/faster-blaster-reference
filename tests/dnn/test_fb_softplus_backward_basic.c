#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_softplus_backward_basic(void) {
    TEST_CASE("fb_softplus_backward uses sigmoid(x) for the local derivative");

    const float grad_out[3] = {1.0f, 2.0f, 3.0f};
    const float input[3] = {0.0f, 1.0f, -1.0f};
    float grad_in[3] = {0.0f};

    fb_status_t status = fb_softplus_backward(3, grad_out, input, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_softplus_backward status");
    ASSERT_EQ_FLT(grad_in[0], 0.5f, 1e-6f, "softplus backward elem0");
    ASSERT_EQ_FLT(grad_in[1], 1.4621172f, 1e-6f, "softplus backward elem1");
    ASSERT_EQ_FLT(grad_in[2], 0.8068243f, 1e-6f, "softplus backward elem2");
}

static void test_fb_softplus_backward_saturation(void) {
    TEST_CASE("fb_softplus_backward approaches one or zero at extreme inputs");

    const float grad_out[2] = {1.0f, 1.0f};
    const float input[2] = {20.0f, -20.0f};
    float grad_in[2] = {0.0f, 0.0f};

    fb_status_t status = fb_softplus_backward(2, grad_out, input, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_softplus_backward saturation status");
    ASSERT_EQ_FLT(grad_in[0], 1.0f, 1e-6f, "softplus backward positive saturation");
    ASSERT_EQ_FLT(grad_in[1], 0.0f, 1e-6f, "softplus backward negative saturation");
}

static void test_fb_softplus_backward_invalid_args(void) {
    TEST_CASE("fb_softplus_backward rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    const float input[1] = {0.0f};
    float grad_in[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_softplus_backward(1, NULL, input, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "softplus backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_softplus_backward(1, grad_out, NULL, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "softplus backward rejects null input");
    ASSERT_EQ_INT((int)fb_softplus_backward(1, grad_out, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "softplus backward rejects null output");
    ASSERT_EQ_INT((int)fb_softplus_backward(0, grad_out, input, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "softplus backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_softplus_backward basic");
    reset_test_stats();

    test_fb_softplus_backward_basic();
    test_fb_softplus_backward_saturation();
    test_fb_softplus_backward_invalid_args();

    print_test_summary("fb_softplus_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}