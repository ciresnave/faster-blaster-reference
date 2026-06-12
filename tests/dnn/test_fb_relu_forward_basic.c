#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_relu_forward(int n, const float *x, float *y);

static void test_fb_relu_forward_basic(void) {
    TEST_CASE("fb_relu_forward clamps negative values to zero");

    const float input[4] = {-2.0f, -0.5f, 0.0f, 3.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_relu_forward(4, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_relu_forward status");
    ASSERT_EQ_FLT(output[0], 0.0f, 1e-6f, "relu elem0");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "relu elem1");
    ASSERT_EQ_FLT(output[2], 0.0f, 1e-6f, "relu elem2");
    ASSERT_EQ_FLT(output[3], 3.0f, 1e-6f, "relu elem3");
}

static void test_fb_relu_forward_positive_boundary(void) {
    TEST_CASE("fb_relu_forward leaves positive inputs unchanged");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_relu_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_relu_forward positive status");
    ASSERT_EQ_FLT(output[0], 1.0f, 1e-6f, "relu positive elem0");
    ASSERT_EQ_FLT(output[1], 2.0f, 1e-6f, "relu positive elem1");
}

static void test_fb_relu_forward_invalid_args(void) {
    TEST_CASE("fb_relu_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_relu_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "relu rejects null input");
    ASSERT_EQ_INT((int)fb_relu_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "relu rejects null output");
    ASSERT_EQ_INT((int)fb_relu_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "relu rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_relu_forward basic");
    reset_test_stats();

    test_fb_relu_forward_basic();
    test_fb_relu_forward_positive_boundary();
    test_fb_relu_forward_invalid_args();

    print_test_summary("fb_relu_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
