#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_leaky_relu_forward(int n, const float *x, float *y, float neg_slope);

static void test_fb_leaky_relu_forward_basic(void) {
    TEST_CASE("fb_leaky_relu_forward applies the negative slope only to negative inputs");

    const float input[4] = {-2.0f, -1.0f, 0.0f, 3.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_leaky_relu_forward(4, input, output, 0.1f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_leaky_relu_forward status");
    ASSERT_EQ_FLT(output[0], -0.2f, 1e-6f, "leaky relu elem0");
    ASSERT_EQ_FLT(output[1], -0.1f, 1e-6f, "leaky relu elem1");
    ASSERT_EQ_FLT(output[2], 0.0f, 1e-6f, "leaky relu elem2");
    ASSERT_EQ_FLT(output[3], 3.0f, 1e-6f, "leaky relu elem3");
}

static void test_fb_leaky_relu_forward_zero_slope(void) {
    TEST_CASE("fb_leaky_relu_forward with zero slope behaves like ReLU");

    const float input[2] = {-2.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_leaky_relu_forward(2, input, output, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_leaky_relu_forward zero slope status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "leaky relu zero slope elem0");
    ASSERT_EQ_FLT(output[1], 2.0f, 1e-6f, "leaky relu zero slope elem1");
}

static void test_fb_leaky_relu_forward_invalid_args(void) {
    TEST_CASE("fb_leaky_relu_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_leaky_relu_forward(1, NULL, output, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu rejects null input");
    ASSERT_EQ_INT((int)fb_leaky_relu_forward(1, input, NULL, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu rejects null output");
    ASSERT_EQ_INT((int)fb_leaky_relu_forward(0, input, output, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "leaky relu rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_leaky_relu_forward basic");
    reset_test_stats();

    test_fb_leaky_relu_forward_basic();
    test_fb_leaky_relu_forward_zero_slope();
    test_fb_leaky_relu_forward_invalid_args();

    print_test_summary("fb_leaky_relu_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
