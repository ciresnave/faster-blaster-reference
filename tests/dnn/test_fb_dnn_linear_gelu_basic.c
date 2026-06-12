#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static void test_fb_dnn_linear_gelu_applies_gelu_to_linear_output(void) {
    TEST_CASE("fb_dnn_linear_gelu fuses affine projection with GELU");

    const float input[2] = {1.0F, 0.0F};
    const float weights[4] = {0.0F, 0.0F,
                              1.0F, 0.0F};
    const float bias[2] = {0.0F, 0.0F};
    float output[2] = {0.0F, 0.0F};
    const float expected_gelu_one = 0.5F * (1.0F + erff(0.70710678F));

    fb_status_t status = fb_dnn_linear_gelu(1, 2, 2, input, weights, bias, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_linear_gelu status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_dnn_linear_gelu zero output");
    ASSERT_EQ_FLT(output[1], expected_gelu_one, 1e-6F, "fb_dnn_linear_gelu GELU output");
}

static void test_fb_dnn_linear_gelu_invalid_args(void) {
    TEST_CASE("fb_dnn_linear_gelu rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weights[1] = {1.0F};
    const float bias[1] = {0.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_linear_gelu(1, 1, 1, NULL, weights, bias, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_linear_gelu rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_linear_gelu(1, 1, 1, input, NULL, bias, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_linear_gelu rejects null weights");
    ASSERT_EQ_INT((int)fb_dnn_linear_gelu(1, 1, 1, input, weights, bias, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_linear_gelu rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_linear_gelu basic");
    reset_test_stats();

    test_fb_dnn_linear_gelu_applies_gelu_to_linear_output();
    test_fb_dnn_linear_gelu_invalid_args();

    print_test_summary("fb_dnn_linear_gelu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}