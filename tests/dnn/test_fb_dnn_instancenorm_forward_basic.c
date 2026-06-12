#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_instancenorm_forward_basic(void) {
    TEST_CASE("fb_dnn_instancenorm_forward normalizes each channel independently");

    const float input[4] = {1.0f, 3.0f, 2.0f, 4.0f};
    const float gamma[2] = {2.0f, 1.0f};
    const float beta_norm[2] = {0.5f, -1.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_dnn_instancenorm_forward(1, 2, 1, 2, input, gamma, beta_norm, 0.0f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_instancenorm_forward status");
    ASSERT_EQ_FLT(output[0], -1.5f, 1e-6f, "instance norm ch0 elem0");
    ASSERT_EQ_FLT(output[1], 2.5f, 1e-6f, "instance norm ch0 elem1");
    ASSERT_EQ_FLT(output[2], -2.0f, 1e-6f, "instance norm ch1 elem0");
    ASSERT_EQ_FLT(output[3], 0.0f, 1e-6f, "instance norm ch1 elem1");
}

static void test_fb_dnn_instancenorm_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_instancenorm_forward rejects invalid arguments");

    float output[2] = {0.0f, 0.0f};
    fb_status_t status = fb_dnn_instancenorm_forward(1, 1, 1, 2, NULL, NULL, NULL, 1e-5f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_dnn_instancenorm_forward invalid args");
}

int main(void) {
    TEST_SUITE("fb_dnn_instancenorm_forward basic");
    reset_test_stats();

    test_fb_dnn_instancenorm_forward_basic();
    test_fb_dnn_instancenorm_forward_invalid_args();

    print_test_summary("fb_dnn_instancenorm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}