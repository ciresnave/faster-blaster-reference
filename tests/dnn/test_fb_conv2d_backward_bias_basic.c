#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_conv2d_backward_bias(const float *g, float *db, int k);

static void test_fb_conv2d_backward_bias_reports_unavailable_shape_agnostic_api(void) {
    TEST_CASE("fb_conv2d_backward_bias reports that the shape-agnostic API is not supported");

    const float grad_out[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float grad_bias[1] = {0.0f};

    fb_status_t status = fb_conv2d_backward_bias(grad_out, grad_bias, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_NOT_SUPPORTED,
                  "fb_conv2d_backward_bias status");
}

static void test_fb_conv2d_backward_bias_invalid_args(void) {
    TEST_CASE("fb_conv2d_backward_bias rejects invalid arguments");

    const float grad_out[1] = {1.0f};
    float grad_bias[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_conv2d_backward_bias(NULL, grad_bias, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_backward_bias rejects null grad_out");
    ASSERT_EQ_INT((int)fb_conv2d_backward_bias(grad_out, NULL, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_backward_bias rejects null grad_bias");
    ASSERT_EQ_INT((int)fb_conv2d_backward_bias(grad_out, grad_bias, 0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_conv2d_backward_bias rejects nonpositive k");
}

int main(void) {
    TEST_SUITE("fb_conv2d_backward_bias basic");
    reset_test_stats();

    test_fb_conv2d_backward_bias_reports_unavailable_shape_agnostic_api();
    test_fb_conv2d_backward_bias_invalid_args();

    print_test_summary("fb_conv2d_backward_bias basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}