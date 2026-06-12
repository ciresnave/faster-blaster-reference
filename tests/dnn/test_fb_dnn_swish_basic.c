#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static float expected_swish_beta(float x, float beta) {
    return x / (1.0f + expf(-beta * x));
}

static void test_fb_dnn_swish_beta_one(void) {
    TEST_CASE("fb_dnn_swish with beta=1 matches x * sigmoid(x)");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_dnn_swish(3, input, output, 1.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_swish beta1 status");
    ASSERT_EQ_FLT(output[0], expected_swish_beta(input[0], 1.0f), 1e-6f, "swish beta1 elem0");
    ASSERT_EQ_FLT(output[1], expected_swish_beta(input[1], 1.0f), 1e-6f, "swish beta1 elem1");
    ASSERT_EQ_FLT(output[2], expected_swish_beta(input[2], 1.0f), 1e-6f, "swish beta1 elem2");
}

static void test_fb_dnn_swish_custom_beta(void) {
    TEST_CASE("fb_dnn_swish honors non-unit beta");

    const float input[2] = {1.0f, -1.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_dnn_swish(2, input, output, 2.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_swish beta2 status");
    ASSERT_EQ_FLT(output[0], expected_swish_beta(input[0], 2.0f), 1e-6f, "swish beta2 elem0");
    ASSERT_EQ_FLT(output[1], expected_swish_beta(input[1], 2.0f), 1e-6f, "swish beta2 elem1");
}

static void test_fb_dnn_swish_invalid_args(void) {
    TEST_CASE("fb_dnn_swish rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_swish(1, NULL, output, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_swish rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_swish(1, input, NULL, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_swish rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_swish(0, input, output, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_swish rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_swish basic");
    reset_test_stats();

    test_fb_dnn_swish_beta_one();
    test_fb_dnn_swish_custom_beta();
    test_fb_dnn_swish_invalid_args();

    print_test_summary("fb_dnn_swish basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}