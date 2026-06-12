#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_layer_norm_forward(const float *input, const float *gamma,
                                         const float *beta, float *output,
                                         int n_outer, int n_inner, float eps);

static void test_fb_layer_norm_forward_basic(void) {
    TEST_CASE("fb_layer_norm_forward normalizes each outer row independently");

    const float input[4] = {1.0f, 3.0f, 2.0f, 6.0f};
    const float gamma[2] = {2.0f, 1.0f};
    const float beta[2] = {0.5f, -1.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_layer_norm_forward(input, gamma, beta, output, 2, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_layer_norm_forward status");
    ASSERT_EQ_FLT(output[0], -1.5f, 1e-6f, "layer norm row0 elem0");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "layer norm row0 elem1");
    ASSERT_EQ_FLT(output[2], -1.5f, 1e-6f, "layer norm row1 elem0");
    ASSERT_EQ_FLT(output[3], 0.0f, 1e-6f, "layer norm row1 elem1");
}

static void test_fb_layer_norm_forward_defaults(void) {
    TEST_CASE("fb_layer_norm_forward defaults gamma and beta to identity");

    const float input[2] = {1.0f, 3.0f};
    float output[2] = {0.0f, 0.0f};

    fb_status_t status = fb_layer_norm_forward(input, NULL, NULL, output, 1, 2, 0.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_layer_norm_forward defaults status");
    ASSERT_EQ_FLT(output[0], -1.0f, 1e-6f, "layer norm default elem0");
    ASSERT_EQ_FLT(output[1], 1.0f, 1e-6f, "layer norm default elem1");
}

static void test_fb_layer_norm_forward_invalid_args(void) {
    TEST_CASE("fb_layer_norm_forward rejects invalid arguments");

    const float input[2] = {1.0f, 2.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_layer_norm_forward(NULL, NULL, NULL, output, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "layer norm rejects null input");
    ASSERT_EQ_INT((int)fb_layer_norm_forward(input, NULL, NULL, NULL, 1, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "layer norm rejects null output");
    ASSERT_EQ_INT((int)fb_layer_norm_forward(input, NULL, NULL, output, 0, 2, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "layer norm rejects zero outer size");
    ASSERT_EQ_INT((int)fb_layer_norm_forward(input, NULL, NULL, output, 1, 0, 1e-5f),
                  (int)FB_STATUS_INVALID_ARG,
                  "layer norm rejects zero inner size");
}

int main(void) {
    TEST_SUITE("fb_layer_norm_forward basic");
    reset_test_stats();

    test_fb_layer_norm_forward_basic();
    test_fb_layer_norm_forward_defaults();
    test_fb_layer_norm_forward_invalid_args();

    print_test_summary("fb_layer_norm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}