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

static void test_fb_dnn_avgpool_backward_evenly_distributes_gradient(void) {
    TEST_CASE("fb_dnn_avgpool_backward splits gradient across the pooling window");

    const float grad_out[1] = {8.0F};
    float grad_input[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc();

    fb_status_t status = fb_dnn_avgpool_backward(grad_out, grad_input, &desc);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_avgpool_backward status");
    ASSERT_EQ_FLT(grad_input[0], 2.0F, 1e-6F, "avgpool backward slot 0");
    ASSERT_EQ_FLT(grad_input[1], 2.0F, 1e-6F, "avgpool backward slot 1");
    ASSERT_EQ_FLT(grad_input[2], 2.0F, 1e-6F, "avgpool backward slot 2");
    ASSERT_EQ_FLT(grad_input[3], 2.0F, 1e-6F, "avgpool backward slot 3");
}

static void test_fb_dnn_avgpool_backward_invalid_args(void) {
    TEST_CASE("fb_dnn_avgpool_backward rejects invalid arguments");

    const float grad_out[1] = {1.0F};
    float grad_input[1] = {0.0F};
    fb_dnn_pool_desc_t desc = make_pool_desc();

    ASSERT_EQ_INT((int)fb_dnn_avgpool_backward(NULL, grad_input, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_avgpool_backward rejects null grad_out");
    ASSERT_EQ_INT((int)fb_dnn_avgpool_backward(grad_out, NULL, &desc),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_avgpool_backward rejects null grad_input");
    ASSERT_EQ_INT((int)fb_dnn_avgpool_backward(grad_out, grad_input, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_avgpool_backward rejects null desc");
}

int main(void) {
    TEST_SUITE("fb_dnn_avgpool_backward basic");
    reset_test_stats();

    test_fb_dnn_avgpool_backward_evenly_distributes_gradient();
    test_fb_dnn_avgpool_backward_invalid_args();

    print_test_summary("fb_dnn_avgpool_backward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}