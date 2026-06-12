#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

extern fb_status_t fb_swish_forward(int n, const float *x, float *y);

static float expected_swish(float x) {
    return x * (1.0F / (1.0F + expf(-x)));
}

static void test_fb_swish_forward_basic(void) {
    TEST_CASE("fb_swish_forward matches x * sigmoid(x)");

    const float input[3] = {0.0F, 1.0F, -1.0F};
    float output[3] = {0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_swish_forward(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_swish_forward status");
    ASSERT_EQ_FLT(output[0], expected_swish(input[0]), 1e-6F, "swish elem0");
    ASSERT_EQ_FLT(output[1], expected_swish(input[1]), 1e-6F, "swish elem1");
    ASSERT_EQ_FLT(output[2], expected_swish(input[2]), 1e-6F, "swish elem2");
}

static void test_fb_swish_forward_asymptotes(void) {
    TEST_CASE("fb_swish_forward approaches x on large positives and zero on large negatives");

    const float input[2] = {20.0F, -20.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_swish_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_swish_forward asymptote status");
    ASSERT_TRUE(output[0] > 19.999F && output[0] < 20.001F, "swish positive asymptote");
    ASSERT_TRUE(fabsf(output[1]) < 1e-6F, "swish negative asymptote");
}

static void test_fb_swish_forward_invalid_args(void) {
    TEST_CASE("fb_swish_forward rejects invalid arguments");

    const float input[1] = {0.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_swish_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "swish rejects null input");
    ASSERT_EQ_INT((int)fb_swish_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "swish rejects null output");
    ASSERT_EQ_INT((int)fb_swish_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "swish rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_swish_forward basic");
    reset_test_stats();

    test_fb_swish_forward_basic();
    test_fb_swish_forward_asymptotes();
    test_fb_swish_forward_invalid_args();

    print_test_summary("fb_swish_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}

