#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_softmax_forward(const float *input, float *output, int batch, int n_classes);

static void test_fb_softmax_forward_basic(void) {
    TEST_CASE("fb_softmax_forward matches the canonical three-class example");

    const float input[3] = {1.0f, 2.0f, 3.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_softmax_forward(input, output, 1, 3);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_softmax_forward status");
    ASSERT_EQ_FLT(output[0], 0.0900306f, 1e-6f, "softmax elem0");
    ASSERT_EQ_FLT(output[1], 0.2447285f, 1e-6f, "softmax elem1");
    ASSERT_EQ_FLT(output[2], 0.6652410f, 1e-6f, "softmax elem2");
    ASSERT_EQ_FLT(output[0] + output[1] + output[2], 1.0f, 1e-6f, "softmax sum");
}

static void test_fb_softmax_forward_multi_batch(void) {
    TEST_CASE("fb_softmax_forward handles multiple rows independently");

    const float input[4] = {1.0f, 2.0f, 0.0f, 0.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_softmax_forward(input, output, 2, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_softmax_forward multi-batch status");
    ASSERT_EQ_FLT(output[0], 0.2689414f, 1e-6f, "softmax row0 elem0");
    ASSERT_EQ_FLT(output[1], 0.7310586f, 1e-6f, "softmax row0 elem1");
    ASSERT_EQ_FLT(output[2], 0.5f, 1e-6f, "softmax row1 elem0");
    ASSERT_EQ_FLT(output[3], 0.5f, 1e-6f, "softmax row1 elem1");
}

static void test_fb_softmax_forward_invalid_args(void) {
    TEST_CASE("fb_softmax_forward rejects invalid arguments");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f};

    ASSERT_EQ_INT((int)fb_softmax_forward(NULL, output, 1, 2), (int)FB_STATUS_INVALID_ARG,
                  "softmax rejects null input");
    ASSERT_EQ_INT((int)fb_softmax_forward(input, NULL, 1, 2), (int)FB_STATUS_INVALID_ARG,
                  "softmax rejects null output");
    ASSERT_EQ_INT((int)fb_softmax_forward(input, output, 0, 2), (int)FB_STATUS_INVALID_ARG,
                  "softmax rejects zero batch");
    ASSERT_EQ_INT((int)fb_softmax_forward(input, output, 1, 0), (int)FB_STATUS_INVALID_ARG,
                  "softmax rejects zero class count");
}

int main(void) {
    TEST_SUITE("fb_softmax_forward basic");
    reset_test_stats();

    test_fb_softmax_forward_basic();
    test_fb_softmax_forward_multi_batch();
    test_fb_softmax_forward_invalid_args();

    print_test_summary("fb_softmax_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
