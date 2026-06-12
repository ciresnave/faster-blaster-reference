#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static float expected_mish_grad(float x) {
    float softplus = log1pf(expf(x));
    float tanh_softplus = tanhf(softplus);
    float sigmoid = 1.0F / (1.0F + expf(-x));
    return tanh_softplus + (x * ((1.0F - (tanh_softplus * tanh_softplus)) * sigmoid));
}

static void test_fb_mish_backward_basic(void) {
    TEST_CASE("fb_mish_backward matches the analytic mish derivative");

    const float grad_out[3] = {1.0F, 2.0F, 3.0F};
    const float input[3] = {0.0F, 1.0F, -1.0F};
    float grad_in[3] = {0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_mish_backward(3, grad_out, input, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_mish_backward status");
    ASSERT_EQ_FLT(grad_in[0], grad_out[0] * expected_mish_grad(input[0]), 1e-6F,
                  "mish backward elem0");
    ASSERT_EQ_FLT(grad_in[1], grad_out[1] * expected_mish_grad(input[1]), 1e-6F,
                  "mish backward elem1");
    ASSERT_EQ_FLT(grad_in[2], grad_out[2] * expected_mish_grad(input[2]), 1e-6F,
                  "mish backward elem2");
}

static void test_fb_mish_backward_extreme_inputs(void) {
    TEST_CASE("fb_mish_backward approaches one on large positives and zero on large negatives");

    const float grad_out[2] = {1.0F, 1.0F};
    const float input[2] = {20.0F, -20.0F};
    float grad_in[2] = {0.0F, 0.0F};

    fb_status_t status = fb_mish_backward(2, grad_out, input, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_mish_backward extreme-input status");
    ASSERT_EQ_FLT(grad_in[0], 1.0F, 1e-6F, "mish backward positive asymptote");
    ASSERT_TRUE(fabsf(grad_in[1]) < 1e-6F, "mish backward negative asymptote");
}

static void test_fb_mish_backward_invalid_args(void) {
    TEST_CASE("fb_mish_backward rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    const float input[1] = {0.0F};
    float grad_in[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_mish_backward(1, NULL, input, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "mish backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_mish_backward(1, grad_out, NULL, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "mish backward rejects null input");
    ASSERT_EQ_INT((int)fb_mish_backward(1, grad_out, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "mish backward rejects null output");
    ASSERT_EQ_INT((int)fb_mish_backward(0, grad_out, input, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "mish backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_mish_backward basic");
    reset_test_stats();

    test_fb_mish_backward_basic();
    test_fb_mish_backward_extreme_inputs();
    test_fb_mish_backward_invalid_args();

    print_test_summary("fb_mish_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}

