#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_dropout_backward_masks_gradient(void) {
    TEST_CASE("fb_dnn_dropout_backward keeps only gradients for retained activations");

    const float grad_out[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    const int mask[4] = {1, 0, 1, 0};
    float grad_input[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_dnn_dropout_backward(4, grad_out, mask, grad_input);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_dropout_backward status");
    ASSERT_EQ_FLT(grad_input[0], 1.0F, 1e-6F, "dropout backward slot 0");
    ASSERT_EQ_FLT(grad_input[1], 0.0F, 1e-6F, "dropout backward slot 1");
    ASSERT_EQ_FLT(grad_input[2], 3.0F, 1e-6F, "dropout backward slot 2");
    ASSERT_EQ_FLT(grad_input[3], 0.0F, 1e-6F, "dropout backward slot 3");
}

static void test_fb_dnn_dropout_backward_invalid_args(void) {
    TEST_CASE("fb_dnn_dropout_backward rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    const int mask[1] = {1};
    float grad_input[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_dropout_backward(1, NULL, mask, grad_input),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_dropout_backward rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_dropout_backward(1, grad_out, NULL, grad_input),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_dropout_backward rejects null mask");
    ASSERT_EQ_INT((int)fb_dnn_dropout_backward(1, grad_out, mask, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_dropout_backward rejects null grad_input");
}

int main(void) {
    TEST_SUITE("fb_dnn_dropout_backward basic");
    reset_test_stats();

    test_fb_dnn_dropout_backward_masks_gradient();
    test_fb_dnn_dropout_backward_invalid_args();

    print_test_summary("fb_dnn_dropout_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}