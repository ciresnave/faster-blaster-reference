#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_linear_relu_applies_relu_to_linear_output(void) {
    TEST_CASE("fb_dnn_linear_relu fuses affine projection with ReLU");

    const float input[2] = {1.0F, -1.0F};
    const float weights[4] = {2.0F, 1.0F,
                              -1.0F, 3.0F};
    const float bias[2] = {-2.0F, 5.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_dnn_linear_relu(1, 2, 2, input, weights, bias, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_linear_relu status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_dnn_linear_relu first output");
    ASSERT_EQ_FLT(output[1], 1.0F, 1e-6F, "fb_dnn_linear_relu second output");
}

static void test_fb_dnn_linear_relu_invalid_args(void) {
    TEST_CASE("fb_dnn_linear_relu rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weights[1] = {1.0F};
    const float bias[1] = {0.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_linear_relu(1, 1, 1, NULL, weights, bias, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_linear_relu rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_linear_relu(1, 1, 1, input, NULL, bias, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_linear_relu rejects null weights");
    ASSERT_EQ_INT((int)fb_dnn_linear_relu(1, 1, 1, input, weights, bias, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_linear_relu rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_linear_relu basic");
    reset_test_stats();

    test_fb_dnn_linear_relu_applies_relu_to_linear_output();
    test_fb_dnn_linear_relu_invalid_args();

    print_test_summary("fb_dnn_linear_relu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}