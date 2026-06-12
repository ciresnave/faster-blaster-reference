#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_equivariant_mlp_rejects_invalid_args(void) {
    TEST_CASE("fb_equivariant_mlp rejects invalid arguments");

    const float input[2] = {1.0f, 2.0f};
    const float weights[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float biases[2] = {0.0f, 0.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_equivariant_mlp(NULL, 2, weights, biases, 2, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_mlp rejects null input");
    ASSERT_EQ_INT((int)fb_equivariant_mlp(input, 0, weights, biases, 2, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_mlp rejects nonpositive input dimension");
    ASSERT_EQ_INT((int)fb_equivariant_mlp(input, 2, NULL, biases, 2, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_mlp rejects null weights");
    ASSERT_EQ_INT((int)fb_equivariant_mlp(input, 2, weights, biases, 0, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_mlp rejects nonpositive output dimension");
    ASSERT_EQ_INT((int)fb_equivariant_mlp(input, 2, weights, biases, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_mlp rejects null output");
}

static void test_fb_equivariant_mlp_applies_row_major_affine_transform(void) {
    TEST_CASE("fb_equivariant_mlp applies the documented row-major affine transform");

    const float input[3] = {1.0f, -2.0f, 0.5f};
    const float weights[6] = {
        2.0f, 0.0f, -1.0f,
        -1.0f, 3.0f, 4.0f
    };
    const float biases[2] = {0.25f, -0.5f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_equivariant_mlp(input, 3, weights, biases, 2, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_equivariant_mlp status");
    ASSERT_EQ_FLT(output[0], 1.75f, 1e-6f, "fb_equivariant_mlp output[0]");
    ASSERT_EQ_FLT(output[1], -5.5f, 1e-6f, "fb_equivariant_mlp output[1]");
}

static void test_fb_equivariant_mlp_accepts_null_biases(void) {
    TEST_CASE("fb_equivariant_mlp treats null biases as zeros");

    const float input[2] = {2.0f, 3.0f};
    const float weights[4] = {
        1.0f, 1.0f,
        -1.0f, 2.0f
    };
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_equivariant_mlp(input, 2, weights, NULL, 2, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_equivariant_mlp null-bias status");
    ASSERT_EQ_FLT(output[0], 5.0f, 1e-6f, "fb_equivariant_mlp null-bias output[0]");
    ASSERT_EQ_FLT(output[1], 4.0f, 1e-6f, "fb_equivariant_mlp null-bias output[1]");
}

int main(void) {
    TEST_SUITE("fb_equivariant_mlp basic");
    reset_test_stats();

    test_fb_equivariant_mlp_rejects_invalid_args();
    test_fb_equivariant_mlp_applies_row_major_affine_transform();
    test_fb_equivariant_mlp_accepts_null_biases();

    print_test_summary("fb_equivariant_mlp basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}