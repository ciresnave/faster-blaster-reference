#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static float expected_gelu_grad(float x) {
    const float inv_sqrt2 = 0.70710678118F;
    const float inv_sqrt2pi = 0.39894228040F;
    float cdf = 0.5F * (1.0F + erff(x * inv_sqrt2));
    float pdf = expf(-0.5F * x * x) * inv_sqrt2pi;
    return cdf + x * pdf;
}

static void test_fb_gelu_backward_basic(void) {
    TEST_CASE("fb_gelu_backward matches the analytic GELU derivative");

    const float grad_out[3] = {1.0F, 2.0F, 3.0F};
    const float input[3] = {0.0F, 1.0F, -1.0F};
    float grad_in[3] = {0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_gelu_backward(3, grad_out, input, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_gelu_backward status");
    ASSERT_EQ_FLT(grad_in[0], grad_out[0] * expected_gelu_grad(input[0]), 1e-6F,
                  "gelu backward elem0");
    ASSERT_EQ_FLT(grad_in[1], grad_out[1] * expected_gelu_grad(input[1]), 1e-6F,
                  "gelu backward elem1");
    ASSERT_EQ_FLT(grad_in[2], grad_out[2] * expected_gelu_grad(input[2]), 1e-6F,
                  "gelu backward elem2");
}

static void test_fb_gelu_backward_zero_upstream_gradient(void) {
    TEST_CASE("fb_gelu_backward returns zero when upstream gradient is zero");

    const float grad_out[2] = {0.0F, 0.0F};
    const float input[2] = {2.0F, -2.0F};
    float grad_in[2] = {1.0F, 1.0F};

    fb_status_t status = fb_gelu_backward(2, grad_out, input, grad_in);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_gelu_backward zero upstream status");
    ASSERT_EQ_FLT(grad_in[0], 0.0F, 1e-6F, "gelu backward zero upstream elem0");
    ASSERT_EQ_FLT(grad_in[1], 0.0F, 1e-6F, "gelu backward zero upstream elem1");
}

static void test_fb_gelu_backward_invalid_args(void) {
    TEST_CASE("fb_gelu_backward rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    const float input[1] = {0.0F};
    float grad_in[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gelu_backward(1, NULL, input, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "gelu backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_gelu_backward(1, grad_out, NULL, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "gelu backward rejects null input");
    ASSERT_EQ_INT((int)fb_gelu_backward(1, grad_out, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "gelu backward rejects null output");
    ASSERT_EQ_INT((int)fb_gelu_backward(0, grad_out, input, grad_in), (int)FB_STATUS_INVALID_ARG,
                  "gelu backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_gelu_backward basic");
    reset_test_stats();

    test_fb_gelu_backward_basic();
    test_fb_gelu_backward_zero_upstream_gradient();
    test_fb_gelu_backward_invalid_args();

    print_test_summary("fb_gelu_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}

