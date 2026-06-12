#include "fb_dnn.h"
#include "test_common.h"

extern fb_status_t fb_elu_forward(int n, const float *x, float *y, float alpha);

static void test_fb_elu_forward_basic(void) {
    TEST_CASE("fb_elu_forward matches the standard ELU definition");

    const float input[3] = {-1.0f, 0.0f, 2.0f};
    float output[3] = {0.0f};

    fb_status_t status = fb_elu_forward(3, input, output, 1.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_elu_forward status");
    ASSERT_EQ_FLT(output[0], -0.6321206f, 1e-6f, "elu elem0");
    ASSERT_EQ_FLT(output[1], 0.0f, 1e-6f, "elu elem1");
    ASSERT_EQ_FLT(output[2], 2.0f, 1e-6f, "elu elem2");
}

static void test_fb_elu_forward_alpha_scaling(void) {
    TEST_CASE("fb_elu_forward scales the negative branch by alpha");

    const float input[1] = {-1.0f};
    float output[1] = {0.0f};

    fb_status_t status = fb_elu_forward(1, input, output, 2.0f);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_elu_forward alpha scaling status");
    ASSERT_EQ_FLT(output[0], -1.2642412f, 1e-6f, "elu alpha scaling");
}

static void test_fb_elu_forward_invalid_args(void) {
    TEST_CASE("fb_elu_forward rejects invalid arguments");

    const float input[1] = {0.0f};
    float output[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_elu_forward(1, NULL, output, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu rejects null input");
    ASSERT_EQ_INT((int)fb_elu_forward(1, input, NULL, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu rejects null output");
    ASSERT_EQ_INT((int)fb_elu_forward(0, input, output, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  "elu rejects zero length");
}

int main(void) {
    TEST_SUITE("fb_elu_forward basic");
    reset_test_stats();

    test_fb_elu_forward_basic();
    test_fb_elu_forward_alpha_scaling();
    test_fb_elu_forward_invalid_args();

    print_test_summary("fb_elu_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}