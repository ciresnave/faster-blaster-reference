#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

extern fb_status_t fb_mish_forward(int n, const float *x, float *y);

static float expected_mish(float x) {
    return x * tanhf(log1pf(expf(x)));
}

static void test_fb_mish_forward_basic(void) {
    TEST_CASE("fb_mish_forward matches x * tanh(softplus(x))");

    const float input[3] = {0.0F, 1.0F, -1.0F};
    float output[3] = {0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_mish_forward(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_mish_forward status");
    ASSERT_EQ_FLT(output[0], expected_mish(input[0]), 1e-6F, "mish elem0");
    ASSERT_EQ_FLT(output[1], expected_mish(input[1]), 1e-6F, "mish elem1");
    ASSERT_EQ_FLT(output[2], expected_mish(input[2]), 1e-6F, "mish elem2");
}

static void test_fb_mish_forward_asymptotes(void) {
    TEST_CASE("fb_mish_forward approaches x on large positives and zero on large negatives");

    const float input[2] = {20.0F, -20.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_mish_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_mish_forward asymptote status");
    ASSERT_TRUE(output[0] > 19.999F && output[0] < 20.001F, "mish positive asymptote");
    ASSERT_TRUE(fabsf(output[1]) < 1e-6F, "mish negative asymptote");
}

static void test_fb_mish_forward_invalid_args(void) {
    TEST_CASE("fb_mish_forward rejects invalid arguments");

    const float input[1] = {0.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_mish_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "mish rejects null input");
    ASSERT_EQ_INT((int)fb_mish_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "mish rejects null output");
    ASSERT_EQ_INT((int)fb_mish_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "mish rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_mish_forward basic");
    reset_test_stats();

    test_fb_mish_forward_basic();
    test_fb_mish_forward_asymptotes();
    test_fb_mish_forward_invalid_args();

    print_test_summary("fb_mish_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}

