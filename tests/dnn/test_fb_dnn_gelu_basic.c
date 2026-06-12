#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_gelu_basic(void) {
    TEST_CASE("fb_dnn_gelu matches standard GELU reference values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_dnn_gelu(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_gelu status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "gelu elem0");
    ASSERT_EQ_FLT(output[1], 0.8413447f, 1e-6f, "gelu elem1");
    ASSERT_EQ_FLT(output[2], -0.1586553f, 1e-6f, "gelu elem2");
}

static void test_fb_dnn_gelu_monotonicity(void) {
    TEST_CASE("fb_dnn_gelu preserves ordering on a simple positive range");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_dnn_gelu(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_gelu monotonic status");
    ASSERT_TRUE(output[1] > output[0], "gelu output is monotone on positive inputs");
    ASSERT_TRUE(output[1] > 1.9f, "gelu(2) stays close to 2");
}

static void test_fb_dnn_gelu_invalid_args(void) {
    TEST_CASE("fb_dnn_gelu rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_gelu(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_gelu rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_gelu(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_gelu rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_gelu(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_gelu rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dnn_gelu basic");
    reset_test_stats();

    test_fb_dnn_gelu_basic();
    test_fb_dnn_gelu_monotonicity();
    test_fb_dnn_gelu_invalid_args();

    print_test_summary("fb_dnn_gelu basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}