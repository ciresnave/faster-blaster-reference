#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_batchnorm_forward_inference_uses_supplied_stats(void) {
    TEST_CASE("fb_dnn_batchnorm_forward_inference normalizes using the provided mean and variance");

    const float input[2] = {1.0F, 3.0F};
    const float gamma[1] = {2.0F};
    const float beta_norm[1] = {1.0F};
    const float mean[1] = {2.0F};
    const float var[1] = {1.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_dnn_batchnorm_forward_inference(1, 1, 1, 2, input, gamma, beta_norm,
                                                            mean, var, 0.0F, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_batchnorm_forward_inference status");
    ASSERT_EQ_FLT(output[0], -1.0F, 1e-6F, "batchnorm inference first output");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "batchnorm inference second output");
}

static void test_fb_dnn_batchnorm_forward_inference_invalid_args(void) {
    TEST_CASE("fb_dnn_batchnorm_forward_inference rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_batchnorm_forward_inference(1, 1, 1, 1, NULL, NULL, NULL, NULL, NULL, 0.0F, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "batchnorm inference rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_batchnorm_forward_inference(1, 1, 1, 1, input, NULL, NULL, NULL, NULL, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "batchnorm inference rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_batchnorm_forward_inference(1, 1, 0, 1, input, NULL, NULL, NULL, NULL, 0.0F, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "batchnorm inference rejects nonpositive spatial shape");
}

int main(void) {
    TEST_SUITE("fb_dnn_batchnorm_forward_inference basic");
    reset_test_stats();

    test_fb_dnn_batchnorm_forward_inference_uses_supplied_stats();
    test_fb_dnn_batchnorm_forward_inference_invalid_args();

    print_test_summary("fb_dnn_batchnorm_forward_inference basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}