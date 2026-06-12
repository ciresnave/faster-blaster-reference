#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_dropout_forward_is_seed_deterministic(void) {
    TEST_CASE("fb_dnn_dropout_forward produces a deterministic mask for a fixed seed");

    const float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    int mask_a[4] = {0, 0, 0, 0};
    int mask_b[4] = {0, 0, 0, 0};
    float output_a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float output_b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    const float keep_scale = 1.0F / 0.75F;

    fb_status_t status_a = fb_dnn_dropout_forward(4, input, output_a, 0.25F, (uint64_t)1234, mask_a);
    fb_status_t status_b = fb_dnn_dropout_forward(4, input, output_b, 0.25F, (uint64_t)1234, mask_b);

    ASSERT_EQ_INT((int)status_a, (int)FB_STATUS_SUCCESS, "fb_dnn_dropout_forward first status");
    ASSERT_EQ_INT((int)status_b, (int)FB_STATUS_SUCCESS, "fb_dnn_dropout_forward second status");

    for (int index = 0; index < 4; ++index) {
        float expected = mask_a[index] ? input[index] * keep_scale : 0.0F;
        ASSERT_EQ_INT(mask_a[index], mask_b[index], "dropout mask is deterministic");
        ASSERT_EQ_FLT(output_a[index], expected, 1e-6F, "dropout output matches mask and scale");
        ASSERT_EQ_FLT(output_a[index], output_b[index], 1e-6F, "dropout output is deterministic");
    }
}

static void test_fb_dnn_dropout_forward_zero_rate_passthrough(void) {
    TEST_CASE("fb_dnn_dropout_forward keeps all values when the dropout rate is zero");

    const float input[4] = {1.0F, -2.0F, 3.5F, -4.5F};
    int mask[4] = {0, 0, 0, 0};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_dnn_dropout_forward(4, input, output, 0.0F, (uint64_t)7, mask);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_dropout_forward zero-rate status");
    for (int index = 0; index < 4; ++index) {
        ASSERT_EQ_INT(mask[index], 1, "dropout zero-rate mask");
        ASSERT_EQ_FLT(output[index], input[index], 1e-6F, "dropout zero-rate output");
    }
}

static void test_fb_dnn_dropout_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_dropout_forward rejects invalid arguments");

    const float input[1] = {1.0F};
    float output[1] = {0.0F};
    int mask[1] = {0};

    ASSERT_EQ_INT((int)fb_dnn_dropout_forward(1, NULL, output, 0.5F, (uint64_t)1, mask),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_dropout_forward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_dropout_forward(1, input, NULL, 0.5F, (uint64_t)1, mask),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_dropout_forward rejects null output");
    ASSERT_EQ_INT((int)fb_dnn_dropout_forward(0, input, output, 0.5F, (uint64_t)1, mask),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_dropout_forward rejects nonpositive length");
}

int main(void) {
    TEST_SUITE("fb_dnn_dropout_forward basic");
    reset_test_stats();

    test_fb_dnn_dropout_forward_is_seed_deterministic();
    test_fb_dnn_dropout_forward_zero_rate_passthrough();
    test_fb_dnn_dropout_forward_invalid_args();

    print_test_summary("fb_dnn_dropout_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}