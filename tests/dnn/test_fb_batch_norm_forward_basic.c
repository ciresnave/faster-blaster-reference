#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_batch_norm_forward(const float *input, const float *gamma,
                                         const float *beta, const float *running_mean,
                                         const float *running_var, float *output,
                                         int batch, int channels, int hw, float eps);

static void test_fb_batch_norm_forward_basic(void) {
    TEST_CASE("fb_batch_norm_forward applies per-channel affine normalization");

    const float input[8] = {
        1.0f, 3.0f,
        10.0f, 8.0f,
        5.0f, 7.0f,
        9.0f, 12.0f
    };
    const float gamma[2] = {2.0f, -1.0f};
    const float beta[2] = {0.5f, 1.5f};
    const float running_mean[2] = {1.0f, 10.0f};
    const float running_var[2] = {4.0f, 1.0f};
    float output[8] = {0.0f};

    fb_status_t status = fb_batch_norm_forward(input, gamma, beta, running_mean, running_var,
                                               output, 2, 2, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_batch_norm_forward status");
    ASSERT_EQ_FLT(output[0], 0.5f, 1e-6f, "batch norm ch0 sample0 elem0");
    ASSERT_EQ_FLT(output[1], 2.5f, 1e-6f, "batch norm ch0 sample0 elem1");
    ASSERT_EQ_FLT(output[2], 1.5f, 1e-6f, "batch norm ch1 sample0 elem0");
    ASSERT_EQ_FLT(output[3], 3.5f, 1e-6f, "batch norm ch1 sample0 elem1");
    ASSERT_EQ_FLT(output[4], 4.5f, 1e-6f, "batch norm ch0 sample1 elem0");
    ASSERT_EQ_FLT(output[5], 6.5f, 1e-6f, "batch norm ch0 sample1 elem1");
    ASSERT_EQ_FLT(output[6], 2.5f, 1e-6f, "batch norm ch1 sample1 elem0");
    ASSERT_EQ_FLT(output[7], -0.5f, 1e-6f, "batch norm ch1 sample1 elem1");
}

static void test_fb_batch_norm_forward_defaults(void) {
    TEST_CASE("fb_batch_norm_forward uses identity defaults when affine and stats are omitted");

    const float input[4] = {-2.0f, 0.0f, 4.0f, 6.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_batch_norm_forward(input, NULL, NULL, NULL, NULL,
                                               output, 1, 2, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_batch_norm_forward defaults status");
    ASSERT_EQ_FLT(output[0], -2.0f, 1e-6f, "batch norm default elem0");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "batch norm default elem1");
    ASSERT_EQ_FLT(output[2], 4.0f, 1e-6f, "batch norm default elem2");
    ASSERT_EQ_FLT(output[3], 6.0f, 1e-6f, "batch norm default elem3");
}

static void test_fb_batch_norm_forward_invalid_args(void) {
    TEST_CASE("fb_batch_norm_forward rejects invalid arguments");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_batch_norm_forward(NULL, NULL, NULL, NULL, NULL, output,
                                             1, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "batch norm rejects null input");
    ASSERT_EQ_INT((int)fb_batch_norm_forward(input, NULL, NULL, NULL, NULL, NULL,
                                             1, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "batch norm rejects null output");
    ASSERT_EQ_INT((int)fb_batch_norm_forward(input, NULL, NULL, NULL, NULL, output,
                                             0, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "batch norm rejects zero batch");
    ASSERT_EQ_INT((int)fb_batch_norm_forward(input, NULL, NULL, NULL, NULL, output,
                                             1, 0, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "batch norm rejects zero channels");
    ASSERT_EQ_INT((int)fb_batch_norm_forward(input, NULL, NULL, NULL, NULL, output,
                                             1, 1, 0, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "batch norm rejects zero hw");
}

int main(void) {
    TEST_SUITE("fb_batch_norm_forward basic");
    reset_test_stats();

    test_fb_batch_norm_forward_basic();
    test_fb_batch_norm_forward_defaults();
    test_fb_batch_norm_forward_invalid_args();

    print_test_summary("fb_batch_norm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}