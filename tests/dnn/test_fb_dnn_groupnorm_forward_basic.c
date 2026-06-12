#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_groupnorm_forward_basic(void) {
    TEST_CASE("fb_dnn_groupnorm_forward normalizes across grouped channels");

    const float input[4] = {1.0f, 3.0f, 5.0f, 7.0f};
    const float gamma[2] = {1.0f, 2.0f};
    const float beta_norm[2] = {0.0f, -1.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    const float inv_std = 0.4472135955f;

    fb_status_t status = fb_dnn_groupnorm_forward(1, 2, 1, 2, input, 1, gamma, beta_norm, 0.0f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_groupnorm_forward status");
    ASSERT_EQ_FLT(output[0], -3.0f * inv_std, 1e-5f, "group norm elem0");
    ASSERT_EQ_FLT(output[1], -1.0f * inv_std, 1e-5f, "group norm elem1");
    ASSERT_EQ_FLT(output[2], 2.0f * inv_std - 1.0f, 1e-5f, "group norm elem2");
    ASSERT_EQ_FLT(output[3], 6.0f * inv_std - 1.0f, 1e-5f, "group norm elem3");
}

static void test_fb_dnn_groupnorm_forward_invalid_groups(void) {
    TEST_CASE("fb_dnn_groupnorm_forward rejects non-divisible groups");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_dnn_groupnorm_forward(1, 2, 1, 2, input, 3, NULL, NULL, 1e-5f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_dnn_groupnorm_forward invalid groups");
}

int main(void) {
    TEST_SUITE("fb_dnn_groupnorm_forward basic");
    reset_test_stats();

    test_fb_dnn_groupnorm_forward_basic();
    test_fb_dnn_groupnorm_forward_invalid_groups();

    print_test_summary("fb_dnn_groupnorm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}