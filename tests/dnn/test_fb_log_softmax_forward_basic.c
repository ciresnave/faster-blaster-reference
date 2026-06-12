#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_log_softmax_forward(const float *input, float *output, int batch, int n_classes);

static void test_fb_log_softmax_forward_basic(void) {
    TEST_CASE("fb_log_softmax_forward matches the canonical three-class example");

    const float input[3] = {1.0f, 2.0f, 3.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_log_softmax_forward(input, output, 1, 3);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_log_softmax_forward status");
    ASSERT_EQ_FLT(output[0], -2.4076060f, 1e-6f, "log softmax elem0");
    ASSERT_EQ_FLT(output[1], -1.4076060f, 1e-6f, "log softmax elem1");
    ASSERT_EQ_FLT(output[2], -0.4076060f, 1e-6f, "log softmax elem2");
}

static void test_fb_log_softmax_forward_equal_inputs(void) {
    TEST_CASE("fb_log_softmax_forward returns identical values for identical logits");

    const float input[2] = {100.0f, 100.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_log_softmax_forward(input, output, 1, 2);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_log_softmax_forward equal-input status");
    ASSERT_EQ_FLT(output[0], -0.6931472f, 2e-6f, "log softmax equal elem0");
    ASSERT_EQ_FLT(output[1], -0.6931472f, 2e-6f, "log softmax equal elem1");
}

static void test_fb_log_softmax_forward_invalid_args(void) {
    TEST_CASE("fb_log_softmax_forward rejects invalid arguments");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f};

    ASSERT_EQ_INT((int)fb_log_softmax_forward(NULL, output, 1, 2), (int)FB_STATUS_INVALID_ARG,
                  "log softmax rejects null input");
    ASSERT_EQ_INT((int)fb_log_softmax_forward(input, NULL, 1, 2), (int)FB_STATUS_INVALID_ARG,
                  "log softmax rejects null output");
    ASSERT_EQ_INT((int)fb_log_softmax_forward(input, output, 0, 2), (int)FB_STATUS_INVALID_ARG,
                  "log softmax rejects zero batch");
    ASSERT_EQ_INT((int)fb_log_softmax_forward(input, output, 1, 0), (int)FB_STATUS_INVALID_ARG,
                  "log softmax rejects zero class count");
}

int main(void) {
    TEST_SUITE("fb_log_softmax_forward basic");
    reset_test_stats();

    test_fb_log_softmax_forward_basic();
    test_fb_log_softmax_forward_equal_inputs();
    test_fb_log_softmax_forward_invalid_args();

    print_test_summary("fb_log_softmax_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
