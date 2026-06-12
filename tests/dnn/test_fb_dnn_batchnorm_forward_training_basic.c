#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_batchnorm_forward_training_updates_stats_and_output(void) {
    TEST_CASE("fb_dnn_batchnorm_forward_training computes per-channel statistics and normalized output");

    const float input[2] = {1.0F, 3.0F};
    const float gamma[1] = {2.0F};
    const float beta_norm[1] = {1.0F};
    float output[2] = {0.0F, 0.0F};
    float running_mean[1] = {0.0F};
    float running_var[1] = {0.0F};

    fb_status_t status = fb_dnn_batchnorm_forward_training(1, 1, 1, 2, input, gamma, beta_norm, 0.0F,
                                                           output, running_mean, running_var);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_batchnorm_forward_training status");
    ASSERT_EQ_FLT(running_mean[0], 2.0F, 1e-6F, "batchnorm training running mean");
    ASSERT_EQ_FLT(running_var[0], 1.0F, 1e-6F, "batchnorm training running variance");
    ASSERT_EQ_FLT(output[0], -1.0F, 1e-6F, "batchnorm training first output");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "batchnorm training second output");
}

static void test_fb_dnn_batchnorm_forward_training_invalid_args(void) {
    TEST_CASE("fb_dnn_batchnorm_forward_training rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_batchnorm_forward_training(1, 1, 1, 1, NULL, NULL, NULL, 0.0F, output, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "batchnorm training rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_batchnorm_forward_training(1, 1, 1, 1, input, NULL, NULL, 0.0F, NULL, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "batchnorm training rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_batchnorm_forward_training(0, 1, 1, 1, input, NULL, NULL, 0.0F, output, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "batchnorm training rejects nonpositive shape");
}

int main(void) {
    TEST_SUITE("fb_dnn_batchnorm_forward_training basic");
    reset_test_stats();

    test_fb_dnn_batchnorm_forward_training_updates_stats_and_output();
    test_fb_dnn_batchnorm_forward_training_invalid_args();

    print_test_summary("fb_dnn_batchnorm_forward_training basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}