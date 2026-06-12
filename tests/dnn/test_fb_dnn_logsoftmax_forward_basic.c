#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_logsoftmax_forward_balanced_logits(void) {
    TEST_CASE("fb_dnn_logsoftmax_forward returns log probabilities");

    const float input[2] = {0.0F, 0.0F};
    float output[2] = {0.0F, 0.0F};

    fb_status_t status = fb_dnn_logsoftmax_forward(1, 2, input, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_logsoftmax_forward status");
    ASSERT_EQ_FLT(output[0], -0.69314718F, 1e-6F, "logsoftmax first value");
    ASSERT_EQ_FLT(output[1], -0.69314718F, 1e-6F, "logsoftmax second value");
}

static void test_fb_dnn_logsoftmax_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_logsoftmax_forward rejects invalid arguments");

    const float input[1] = {0.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dnn_logsoftmax_forward(1, 1, NULL, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_logsoftmax_forward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_logsoftmax_forward(1, 1, input, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_logsoftmax_forward rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_logsoftmax_forward(1, 0, input, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_logsoftmax_forward rejects nonpositive width");
}

int main(void) {
    TEST_SUITE("fb_dnn_logsoftmax_forward basic");
    reset_test_stats();

    test_fb_dnn_logsoftmax_forward_balanced_logits();
    test_fb_dnn_logsoftmax_forward_invalid_args();

    print_test_summary("fb_dnn_logsoftmax_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}