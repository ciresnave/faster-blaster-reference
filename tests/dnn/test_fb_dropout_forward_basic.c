#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_dropout_forward(const float *input, float *output, int n,
                                      float p, const float *mask);

static void test_fb_dropout_forward_masked_scaling(void) {
    TEST_CASE("fb_dropout_forward applies the mask and rescales survivors by 1/(1-p)");

    const float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    const float mask[4] = {1.0F, 0.0F, 1.0F, 0.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_dropout_forward(input, output, 4, 0.25F, mask);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dropout_forward status");
    ASSERT_EQ_FLT(output[0], 1.3333334F, 1e-6F, "dropout scaled elem0");
    ASSERT_EQ_FLT(output[1], 0.0F, 1e-6F, "dropout masked elem1");
    ASSERT_EQ_FLT(output[2], 4.0F, 1e-6F, "dropout scaled elem2");
    ASSERT_EQ_FLT(output[3], 0.0F, 1e-6F, "dropout masked elem3");
}

static void test_fb_dropout_forward_full_drop_rate(void) {
    TEST_CASE("fb_dropout_forward with p equal to one zeros the output");

    const float input[2] = {5.0F, 7.0F};
    float output[2] = {1.0F, 1.0F};

    fb_status_t status = fb_dropout_forward(input, output, 2, 1.0F, NULL);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dropout_forward full-drop status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "dropout full-drop elem0");
    ASSERT_EQ_FLT(output[1], 0.0F, 1e-6F, "dropout full-drop elem1");
}

static void test_fb_dropout_forward_invalid_args(void) {
    TEST_CASE("fb_dropout_forward rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_dropout_forward(NULL, output, 1, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG, "dropout rejects null input");
    ASSERT_EQ_INT((int)fb_dropout_forward(input, NULL, 1, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG, "dropout rejects null output");
    ASSERT_EQ_INT((int)fb_dropout_forward(input, output, 0, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG, "dropout rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_dropout_forward basic");
    reset_test_stats();

    test_fb_dropout_forward_masked_scaling();
    test_fb_dropout_forward_full_drop_rate();
    test_fb_dropout_forward_invalid_args();

    print_test_summary("fb_dropout_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
