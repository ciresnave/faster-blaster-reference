#include "fb_dnn.h"
#include "test_common.h"

static fb_dnn_pool_desc_t make_pool_desc(void) {
    fb_dnn_pool_desc_t desc = {
        .batch = 1,
        .channels = 1,
        .height = 2,
        .width = 2,
        .kernel_h = 2,
        .kernel_w = 2,
        .pad_h = 0,
        .pad_w = 0,
        .stride_h = 1,
        .stride_w = 1
    };

    return desc;
}

static void test_fb_dnn_maxpool_backward_uses_indices_when_provided(void) {
    TEST_CASE("fb_dnn_maxpool_backward routes gradient using explicit indices");

    const float grad_out[1] = {7.0F};
    const int indices[1] = {2};
    float grad_input[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc();

    fb_status_t status = fb_dnn_maxpool_backward(NULL, grad_out, indices, grad_input, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_maxpool_backward indexed status");
    ASSERT_EQ_FLT(grad_input[0], 0.0F, 1e-6F, "maxpool backward indexed slot 0");
    ASSERT_EQ_FLT(grad_input[1], 0.0F, 1e-6F, "maxpool backward indexed slot 1");
    ASSERT_EQ_FLT(grad_input[2], 7.0F, 1e-6F, "maxpool backward indexed slot 2");
    ASSERT_EQ_FLT(grad_input[3], 0.0F, 1e-6F, "maxpool backward indexed slot 3");
}

static void test_fb_dnn_maxpool_backward_recomputes_argmax_from_input(void) {
    TEST_CASE("fb_dnn_maxpool_backward recomputes the max location when indices are absent");

    const float input[4] = {1.0F, 9.0F, 3.0F, 4.0F};
    const float grad_out[1] = {5.0F};
    float grad_input[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc();

    fb_status_t status = fb_dnn_maxpool_backward(input, grad_out, NULL, grad_input, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_maxpool_backward argmax status");
    ASSERT_EQ_FLT(grad_input[0], 0.0F, 1e-6F, "maxpool backward argmax slot 0");
    ASSERT_EQ_FLT(grad_input[1], 5.0F, 1e-6F, "maxpool backward argmax slot 1");
    ASSERT_EQ_FLT(grad_input[2], 0.0F, 1e-6F, "maxpool backward argmax slot 2");
    ASSERT_EQ_FLT(grad_input[3], 0.0F, 1e-6F, "maxpool backward argmax slot 3");
}

static void test_fb_dnn_maxpool_backward_invalid_args(void) {
    TEST_CASE("fb_dnn_maxpool_backward rejects invalid arguments");

    const float input[1] = {1.0F};
    const float grad_out[1] = {1.0F};
    float grad_input[1] = {0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc();

    ASSERT_EQ_INT((int)fb_dnn_maxpool_backward(input, NULL, NULL, grad_input, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_maxpool_backward rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_maxpool_backward(input, grad_out, NULL, NULL, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_maxpool_backward rejects null grad_input");
    ASSERT_EQ_INT((int)fb_dnn_maxpool_backward(input, grad_out, NULL, grad_input, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_maxpool_backward rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_dnn_maxpool_backward basic");
    reset_test_stats();

    test_fb_dnn_maxpool_backward_uses_indices_when_provided();
    test_fb_dnn_maxpool_backward_recomputes_argmax_from_input();
    test_fb_dnn_maxpool_backward_invalid_args();

    print_test_summary("fb_dnn_maxpool_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}