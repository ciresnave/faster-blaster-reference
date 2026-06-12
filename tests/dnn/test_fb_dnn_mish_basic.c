#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static float expected_mish(float x) {
    return x * tanhf(log1pf(expf(x)));
}

static void test_fb_dnn_mish_basic(void) {
    TEST_CASE("fb_dnn_mish matches x * tanh(softplus(x))");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_dnn_mish(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_mish status");
    ASSERT_EQ_FLT(output[0], expected_mish(input[0]), 1e-6f, "mish elem0");
    ASSERT_EQ_FLT(output[1], expected_mish(input[1]), 1e-6f, "mish elem1");
    ASSERT_EQ_FLT(output[2], expected_mish(input[2]), 1e-6f, "mish elem2");
}

static void test_fb_dnn_mish_asymptotes(void) {
    TEST_CASE("fb_dnn_mish approaches x on large positives and zero on large negatives");

    const float input[2] = {20.0f, -20.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_dnn_mish(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_mish asymptote status");
    ASSERT_TRUE(output[0] > 19.999f && output[0] < 20.001f, "mish positive asymptote");
    ASSERT_TRUE(fabsf(output[1]) < 1e-6f, "mish negative asymptote");
}

static void test_fb_dnn_mish_invalid_args(void) {
    TEST_CASE("fb_dnn_mish rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_mish(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_mish rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_mish(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_mish rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_mish(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_mish rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_mish basic");
    reset_test_stats();

    test_fb_dnn_mish_basic();
    test_fb_dnn_mish_asymptotes();
    test_fb_dnn_mish_invalid_args();

    print_test_summary("fb_dnn_mish basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}