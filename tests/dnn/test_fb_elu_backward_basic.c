#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_elu_backward_basic(void) {
    TEST_CASE("fb_elu_backward matches the piecewise ELU derivative");

    const float grad_out[3] = {2.0f, 3.0f, 4.0f};
    const float input[3] = {-1.0f, 0.0f, 2.0f};
    float grad_in[3] = {0.0f};

    fb_status_t status = fb_elu_backward(3, grad_out, input, grad_in, 1.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_elu_backward status");
    ASSERT_EQ_FLT(grad_in[0], 0.7357589f, 1e-6f, "elu backward elem0");
    ASSERT_EQ_FLT(grad_in[1], 3.0f, 1e-6f, "elu backward elem1");
    ASSERT_EQ_FLT(grad_in[2], 4.0f, 1e-6f, "elu backward elem2");
}

static void test_fb_elu_backward_alpha_scaling(void) {
    TEST_CASE("fb_elu_backward scales the negative derivative by alpha");

    const float grad_out[1] = {1.0f};
    const float input[1] = {-1.0f};
    float grad_in[1] = {0.0f};

    fb_status_t status = fb_elu_backward(1, grad_out, input, grad_in, 2.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_elu_backward alpha scaling status");
    ASSERT_EQ_FLT(grad_in[0], 0.7357589f, 1e-6f, "elu backward alpha scaling");
}

static void test_fb_elu_backward_invalid_args(void) {
    TEST_CASE("fb_elu_backward rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    const float input[1] = {0.0f};
    float grad_in[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_elu_backward(1, NULL, input, grad_in, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_elu_backward(1, grad_out, NULL, grad_in, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu backward rejects null input");
    ASSERT_EQ_INT((int)fb_elu_backward(1, grad_out, input, NULL, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu backward rejects null output");
    ASSERT_EQ_INT((int)fb_elu_backward(0, grad_out, input, grad_in, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_elu_backward basic");
    reset_test_stats();

    test_fb_elu_backward_basic();
    test_fb_elu_backward_alpha_scaling();
    test_fb_elu_backward_invalid_args();

    print_test_summary("fb_elu_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}