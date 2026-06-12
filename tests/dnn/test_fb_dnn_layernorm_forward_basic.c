#include "fb_dnn.h"
#include "test_common.h"

static void test_fb_dnn_layernorm_forward_basic(void) {
    TEST_CASE("fb_dnn_layernorm_forward normalizes a single row");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float gamma[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    const float beta_norm[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_dnn_layernorm_forward(1, 4, input, gamma, beta_norm, 0.0f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_layernorm_forward status");
    ASSERT_EQ_FLT(output[0], -1.3416408f, 1e-5f, "layernorm elem0");
    ASSERT_EQ_FLT(output[1], -0.4472136f, 1e-5f, "layernorm elem1");
    ASSERT_EQ_FLT(output[2], 0.4472136f, 1e-5f, "layernorm elem2");
    ASSERT_EQ_FLT(output[3], 1.3416408f, 1e-5f, "layernorm elem3");
}

static void test_fb_dnn_layernorm_forward_affine(void) {
    TEST_CASE("fb_dnn_layernorm_forward applies gamma and beta");

    const float input[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float gamma[4] = {2.0f, 2.0f, 2.0f, 2.0f};
    const float beta_norm[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float output[4] = {0.0f};

    fb_status_t status = fb_dnn_layernorm_forward(1, 4, input, gamma, beta_norm, 0.0f, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dnn_layernorm_forward affine status");
    ASSERT_EQ_FLT(output[0], -1.6832816f, 1e-5f, "layernorm affine elem0");
    ASSERT_EQ_FLT(output[1], 0.1055728f, 1e-5f, "layernorm affine elem1");
    ASSERT_EQ_FLT(output[2], 1.8944272f, 1e-5f, "layernorm affine elem2");
    ASSERT_EQ_FLT(output[3], 3.6832816f, 1e-5f, "layernorm affine elem3");
}

static void test_fb_dnn_layernorm_forward_invalid_args(void) {
    TEST_CASE("fb_dnn_layernorm_forward rejects invalid arguments");

    const float input[1] = {1.0f};
    const float gamma[1] = {1.0f};
    const float beta_norm[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_dnn_layernorm_forward(1, 1, NULL, gamma, beta_norm, 1e-5f, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_layernorm_forward rejects null input");
    ASSERT_EQ_INT((int)fb_dnn_layernorm_forward(1, 1, input, gamma, beta_norm, 1e-5f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_dnn_layernorm_forward rejects null output");
}

int main(void) {
    TEST_SUITE("fb_dnn_layernorm_forward basic");
    reset_test_stats();

    test_fb_dnn_layernorm_forward_basic();
    test_fb_dnn_layernorm_forward_affine();
    test_fb_dnn_layernorm_forward_invalid_args();

    print_test_summary("fb_dnn_layernorm_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}