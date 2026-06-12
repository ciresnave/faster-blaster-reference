#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_gelu_forward(int n, const float *x, float *y);

static void test_fb_gelu_forward_basic(void) {
    TEST_CASE("fb_gelu_forward matches standard GELU reference values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_gelu_forward(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_gelu_forward status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "gelu elem0");
    ASSERT_EQ_FLT(output[1], 0.8413447f, 1e-6f, "gelu elem1");
    ASSERT_EQ_FLT(output[2], -0.1586553f, 1e-6f, "gelu elem2");
}

static void test_fb_gelu_forward_monotonicity(void) {
    TEST_CASE("fb_gelu_forward preserves ordering on a simple positive range");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_gelu_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_gelu_forward monotonic status");
    ASSERT_TRUE(output[1] > output[0], "gelu output is monotone on positive inputs");
    ASSERT_TRUE(output[1] > 1.9f, "gelu(2) stays close to 2");
}

static void test_fb_gelu_forward_invalid_args(void) {
    TEST_CASE("fb_gelu_forward rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_gelu_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "gelu rejects null input");
    ASSERT_EQ_INT((int)fb_gelu_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "gelu rejects null output");
    ASSERT_EQ_INT((int)fb_gelu_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "gelu rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_gelu_forward basic");
    reset_test_stats();

    test_fb_gelu_forward_basic();
    test_fb_gelu_forward_monotonicity();
    test_fb_gelu_forward_invalid_args();

    print_test_summary("fb_gelu_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
