/*
 * test_fb_dnn_missing_norms_basic.c - Low-level normalization coverage for
 * fb_instance_norm_forward and fb_group_norm_forward.
 */

#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_instance_norm_forward(const float *input, const float *gamma, const float *beta, float *output,
                                            int batch, int channels, int hw, float eps);
extern fb_status_t fb_group_norm_forward(const float *input, const float *gamma, const float *beta, float *output,
                                         int batch, int channels, int hw, int groups, float eps);

static void test_fb_instance_norm_forward_basic(void) {
    TEST_CASE("fb_instance_norm_forward normalizes each channel independently");

    const float input[4] = {1.0f, 3.0f, 2.0f, 4.0f};
    const float gamma[2] = {2.0f, 1.0f};
    const float beta[2] = {0.5f, -1.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_instance_norm_forward(input, gamma, beta, output, 1, 2, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_instance_norm_forward status");
    ASSERT_EQ_FLT(output[0], -1.5f, 1e-6f, "instance norm ch0 elem0");
    ASSERT_EQ_FLT(output[1], 2.5f, 1e-6f, "instance norm ch0 elem1");
    ASSERT_EQ_FLT(output[2], -2.0f, 1e-6f, "instance norm ch1 elem0");
    ASSERT_EQ_FLT(output[3], 0.0f, 1e-6f, "instance norm ch1 elem1");
}

static void test_fb_instance_norm_forward_invalid_args(void) {
    TEST_CASE("fb_instance_norm_forward rejects invalid arguments");

    float output[2] = {0.0f, 0.0f};
    fb_status_t status = fb_instance_norm_forward(NULL, NULL, NULL, output, 1, 1, 2, 1e-5f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_instance_norm_forward invalid args");
}

static void test_fb_group_norm_forward_basic(void) {
    TEST_CASE("fb_group_norm_forward normalizes across grouped channels");

    const float input[4] = {1.0f, 3.0f, 5.0f, 7.0f};
    const float gamma[2] = {1.0f, 2.0f};
    const float beta[2] = {0.0f, -1.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    const float inv_std = 0.4472135955f;

    fb_status_t status = fb_group_norm_forward(input, gamma, beta, output, 1, 2, 2, 1, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_group_norm_forward status");
    ASSERT_EQ_FLT(output[0], -3.0f * inv_std, 1e-5f, "group norm elem0");
    ASSERT_EQ_FLT(output[1], -1.0f * inv_std, 1e-5f, "group norm elem1");
    ASSERT_EQ_FLT(output[2], 2.0f * inv_std - 1.0f, 1e-5f, "group norm elem2");
    ASSERT_EQ_FLT(output[3], 6.0f * inv_std - 1.0f, 1e-5f, "group norm elem3");
}

static void test_fb_group_norm_forward_invalid_groups(void) {
    TEST_CASE("fb_group_norm_forward rejects non-divisible groups");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_group_norm_forward(input, NULL, NULL, output, 1, 2, 2, 3, 1e-5f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_group_norm_forward invalid groups");
}

int main(void) {
    TEST_SUITE("Missing DNN Norm Tests");
    reset_test_stats();

    test_fb_instance_norm_forward_basic();
    test_fb_instance_norm_forward_invalid_args();
    test_fb_group_norm_forward_basic();
    test_fb_group_norm_forward_invalid_groups();

    print_test_summary("Missing DNN Norm Tests");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}