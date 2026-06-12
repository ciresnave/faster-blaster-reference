#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_residual_block_adds_identity_path_then_relu(void) {
    TEST_CASE("fb_dnn_residual_block falls back to the residual path when convolution weights are zero");

    const float input[9] = {-2.0F, -1.0F, 0.0F,
                            1.0F,  2.0F, 3.0F,
                            -4.0F, 5.0F, -6.0F};
    const float weights[9] = {0.0F, 0.0F, 0.0F,
                              0.0F, 0.0F, 0.0F,
                              0.0F, 0.0F, 0.0F};
    const float expected[9] = {0.0F, 0.0F, 0.0F,
                               1.0F, 2.0F, 3.0F,
                               0.0F, 5.0F, 0.0F};
    float output[9] = {0.0F};

    fb_status_t status = fb_dnn_residual_block(1, 1, 3, 3, input, weights, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_residual_block status");
    for (int index = 0; index < 9; ++index) {
        ASSERT_EQ_FLT(output[index], expected[index], 1e-6F, "fb_dnn_residual_block output");
    }
}

static void test_fb_dnn_residual_block_invalid_args(void) {
    TEST_CASE("fb_dnn_residual_block rejects invalid arguments");

    const float input[1] = {1.0F};
    const float weights[9] = {0.0F, 0.0F, 0.0F,
                              0.0F, 0.0F, 0.0F,
                              0.0F, 0.0F, 0.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_residual_block(1, 1, 3, 3, NULL, weights, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_residual_block rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_residual_block(1, 1, 3, 3, input, weights, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_residual_block rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_residual_block basic");
    reset_test_stats();

    test_fb_dnn_residual_block_adds_identity_path_then_relu();
    test_fb_dnn_residual_block_invalid_args();

    print_test_summary("fb_dnn_residual_block basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}