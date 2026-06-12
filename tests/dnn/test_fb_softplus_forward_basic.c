#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_softplus_forward(int n, const float *x, float *y);

static void test_fb_softplus_forward_basic(void) {
    TEST_CASE("fb_softplus_forward matches standard softplus values");

    const float input[3] = {0.0f, 1.0f, -1.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_softplus_forward(3, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_softplus_forward status");
    ASSERT_EQ_FLT(output[0], 0.6931472f, 1e-6f, "softplus elem0");
    ASSERT_EQ_FLT(output[1], 1.3132616f, 1e-6f, "softplus elem1");
    ASSERT_EQ_FLT(output[2], 0.3132617f, 1e-6f, "softplus elem2");
}

static void test_fb_softplus_forward_asymptotes(void) {
    TEST_CASE("fb_softplus_forward approaches x on large positives and zero on large negatives");

    const float input[2] = {20.0f, -20.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_softplus_forward(2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_softplus_forward asymptote status");
    ASSERT_TRUE(output[0] > 19.999f && output[0] < 20.001f, "softplus positive asymptote");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "softplus negative asymptote");
}

static void test_fb_softplus_forward_invalid_args(void) {
    TEST_CASE("fb_softplus_forward rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_softplus_forward(1, NULL, output), (int)FB_STATUS_INVALID_ARG,
                  "softplus rejects null input");
    ASSERT_EQ_INT((int)fb_softplus_forward(1, input, NULL), (int)FB_STATUS_INVALID_ARG,
                  "softplus rejects null output");
    ASSERT_EQ_INT((int)fb_softplus_forward(0, input, output), (int)FB_STATUS_INVALID_ARG,
                  "softplus rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_softplus_forward basic");
    reset_test_stats();

    test_fb_softplus_forward_basic();
    test_fb_softplus_forward_asymptotes();
    test_fb_softplus_forward_invalid_args();

    print_test_summary("fb_softplus_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}