#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_group_norm_forward(const float *input, const float *gamma,
                                         const float *beta, float *output,
                                         int batch, int channels, int hw,
                                         int groups, float eps);

static void test_fb_group_norm_forward_grouped_basic(void) {
    TEST_CASE("fb_group_norm_forward normalizes across grouped channels");

    const float input[4] = {1.0f, 3.0f, 5.0f, 7.0f};
    const float inv_sqrt5 = 0.4472135955f;
    float output[4] = {0.0f};

    fb_status_t status = fb_group_norm_forward(input, NULL, NULL, output, 1, 2, 2, 1, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_group_norm_forward groups=1 status");
    ASSERT_EQ_FLT(output[0], -3.0f * inv_sqrt5, 1e-5f, "group norm grouped elem0");
    ASSERT_EQ_FLT(output[1], -1.0f * inv_sqrt5, 1e-5f, "group norm grouped elem1");
    ASSERT_EQ_FLT(output[2], 1.0f * inv_sqrt5, 1e-5f, "group norm grouped elem2");
    ASSERT_EQ_FLT(output[3], 3.0f * inv_sqrt5, 1e-5f, "group norm grouped elem3");
}

static void test_fb_group_norm_forward_groups_equal_channels(void) {
    TEST_CASE("fb_group_norm_forward handles the groups-equal-channels boundary");

    const float input[4] = {1.0f, 3.0f, 2.0f, 4.0f};
    const float gamma[2] = {2.0f, 1.0f};
    const float beta[2] = {0.5f, -1.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_group_norm_forward(input, gamma, beta, output, 1, 2, 2, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_group_norm_forward groups=channels status");
    ASSERT_EQ_FLT(output[0], -1.5f, 1e-6f, "group norm groups=channels elem0");
    ASSERT_EQ_FLT(output[1], 2.5f, 1e-6f, "group norm groups=channels elem1");
    ASSERT_EQ_FLT(output[2], -2.0f, 1e-6f, "group norm groups=channels elem2");
    ASSERT_EQ_FLT(output[3], 0.0f, 1e-6f, "group norm groups=channels elem3");
}

static void test_fb_group_norm_forward_invalid_args(void) {
    TEST_CASE("fb_group_norm_forward rejects invalid arguments");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_group_norm_forward(NULL, NULL, NULL, output, 1, 2, 2, 1, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "group norm rejects null input");
    ASSERT_EQ_INT((int)fb_group_norm_forward(input, NULL, NULL, NULL, 1, 2, 2, 1, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "group norm rejects null output");
    ASSERT_EQ_INT((int)fb_group_norm_forward(input, NULL, NULL, output, 1, 2, 2, 0, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "group norm rejects zero groups");
    ASSERT_EQ_INT((int)fb_group_norm_forward(input, NULL, NULL, output, 1, 2, 2, 3, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "group norm rejects non-divisible groups");
}

int main(void) {
    TEST_SUITE("fb_group_norm_forward basic");
    reset_test_stats();

    test_fb_group_norm_forward_grouped_basic();
    test_fb_group_norm_forward_groups_equal_channels();
    test_fb_group_norm_forward_invalid_args();

    print_test_summary("fb_group_norm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}