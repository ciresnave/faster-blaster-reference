#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_leaky_relu_backward_basic(void) {
    TEST_CASE("fb_leaky_relu_backward scales only negative-side gradients");

    const float grad_out[3] = {1.0f, 2.0f, 3.0f};
    const float input[3] = {-2.0f, 0.0f, 2.0f};
    float grad_in[3] = {0.0f};

    fb_status_t status = fb_leaky_relu_backward(3, grad_out, input, grad_in, 0.1f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_leaky_relu_backward status");
    ASSERT_EQ_FLT(grad_in[0], 0.1f, 1e-6f, "leaky relu backward elem0");
    ASSERT_EQ_FLT(grad_in[1], 2.0f, 1e-6f, "leaky relu backward elem1");
    ASSERT_EQ_FLT(grad_in[2], 3.0f, 1e-6f, "leaky relu backward elem2");
}

static void test_fb_leaky_relu_backward_zero_slope(void) {
    TEST_CASE("fb_leaky_relu_backward with zero slope blocks negative gradients");

    const float grad_out[2] = {5.0f, 7.0f};
    const float input[2] = {-1.0f, 0.0f};
    float grad_in[2] = {0.0f, 0.0f};

    fb_status_t status = fb_leaky_relu_backward(2, grad_out, input, grad_in, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_leaky_relu_backward zero slope status");
    ASSERT_EQ_FLT(grad_in[0], 0.0f, 1e-6f, "leaky relu backward zero slope elem0");
    ASSERT_EQ_FLT(grad_in[1], 7.0f, 1e-6f, "leaky relu backward zero slope elem1");
}

static void test_fb_leaky_relu_backward_invalid_args(void) {
    TEST_CASE("fb_leaky_relu_backward rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    const float input[1] = {1.0f};
    float grad_in[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_leaky_relu_backward(1, NULL, input, grad_in, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu backward rejects null upstream gradient");
    ASSERT_EQ_INT((int)fb_leaky_relu_backward(1, grad_out, NULL, grad_in, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu backward rejects null input");
    ASSERT_EQ_INT((int)fb_leaky_relu_backward(1, grad_out, input, NULL, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu backward rejects null output");
    ASSERT_EQ_INT((int)fb_leaky_relu_backward(0, grad_out, input, grad_in, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu backward rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_leaky_relu_backward basic");
    reset_test_stats();

    test_fb_leaky_relu_backward_basic();
    test_fb_leaky_relu_backward_zero_slope();
    test_fb_leaky_relu_backward_invalid_args();

    print_test_summary("fb_leaky_relu_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}