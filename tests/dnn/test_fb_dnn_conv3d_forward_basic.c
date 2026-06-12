#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_conv3d_forward_identity(void) {
    TEST_CASE("fb_dnn_conv3d_forward applies a 1x1x1 identity filter");

    const float input[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};
    const float weights[1] = {1.0f};
    float output[8] = {0.0f};

    fb_status_t status = fb_dnn_conv3d_forward(input, weights, output,
                                               1, 1, 2, 2, 2,
                                               1, 1, 1, 1,
                                               0, 1);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_conv3d_forward status");
    for (int index = 0; index < 8; ++index) {
        ASSERT_EQ_FLT(output[index], input[index], 1e-6f, "fb_dnn_conv3d_forward identity output");
    }
}

static void test_fb_dnn_conv3d_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_conv3d_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    const float weights[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_conv3d_forward(NULL, weights, output,
                                             1, 1, 1, 1, 1,
                                             1, 1, 1, 1,
                                             0, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv3d_forward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_conv3d_forward(input, weights, NULL,
                                             1, 1, 1, 1, 1,
                                             1, 1, 1, 1,
                                             0, 1),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_conv3d_forward rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_conv3d_forward basic");
    reset_test_stats();

    test_fb_dnn_conv3d_forward_identity();
    test_fb_dnn_conv3d_forward_invalid_args();

    print_test_summary("fb_dnn_conv3d_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}