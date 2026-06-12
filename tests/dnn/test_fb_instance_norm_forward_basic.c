#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_instance_norm_forward(const float *input, const float *gamma,
                                            const float *beta, float *output,
                                            int batch, int channels, int hw, float eps);

static void test_fb_instance_norm_forward_basic(void) {
    TEST_CASE("fb_instance_norm_forward normalizes each batch-channel slice independently");

    const float input[4] = {1.0f, 3.0f, 4.0f, 6.0f};
    const float gamma[1] = {2.0f};
    const float beta[1] = {-1.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_instance_norm_forward(input, gamma, beta, output, 2, 1, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_instance_norm_forward status");
    ASSERT_EQ_FLT(output[0], -3.0f, 1e-6f, "instance norm sample0 elem0");
    ASSERT_EQ_FLT(output[1], 1.0f, 1e-6f, "instance norm sample0 elem1");
    ASSERT_EQ_FLT(output[2], -3.0f, 1e-6f, "instance norm sample1 elem0");
    ASSERT_EQ_FLT(output[3], 1.0f, 1e-6f, "instance norm sample1 elem1");
}

static void test_fb_instance_norm_forward_hw_one(void) {
    TEST_CASE("fb_instance_norm_forward collapses to beta when hw is one");

    const float input[2] = {5.0f, 7.0f};
    const float gamma[2] = {3.0f, 4.0f};
    const float beta[2] = {1.0f, -2.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_instance_norm_forward(input, gamma, beta, output, 1, 2, 1, 1e-5f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_instance_norm_forward hw=1 status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "instance norm hw=1 channel0");
    ASSERT_EQ_FLT(output[1], -2.0f, 1e-6f, "instance norm hw=1 channel1");
}

static void test_fb_instance_norm_forward_invalid_args(void) {
    TEST_CASE("fb_instance_norm_forward rejects invalid arguments");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_instance_norm_forward(NULL, NULL, NULL, output, 1, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "instance norm rejects null input");
    ASSERT_EQ_INT((int)fb_instance_norm_forward(input, NULL, NULL, NULL, 1, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "instance norm rejects null output");
    ASSERT_EQ_INT((int)fb_instance_norm_forward(input, NULL, NULL, output, 0, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "instance norm rejects zero batch");
    ASSERT_EQ_INT((int)fb_instance_norm_forward(input, NULL, NULL, output, 1, 0, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "instance norm rejects zero channels");
    ASSERT_EQ_INT((int)fb_instance_norm_forward(input, NULL, NULL, output, 1, 1, 0, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "instance norm rejects zero hw");
}

int main(void) {
    TEST_SUITE("fb_instance_norm_forward basic");
    reset_test_stats();

    test_fb_instance_norm_forward_basic();
    test_fb_instance_norm_forward_hw_one();
    test_fb_instance_norm_forward_invalid_args();

    print_test_summary("fb_instance_norm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}