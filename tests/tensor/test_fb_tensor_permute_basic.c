#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_permute_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_permute basic");
    TEST_CASE("fb_tensor_permute rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const int perm[3] = {2, 0, 1};
    const float input[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};
    float output[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_permute(3, shape, NULL, perm, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_permute rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_permute(3, shape, input, NULL, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_permute rejects null permutation");
    ASSERT_EQ_INT((int)fb_tensor_permute(3, shape, input, perm, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_permute rejects null output");
}

static void test_fb_tensor_permute_reorders_axes(void) {
    TEST_CASE("fb_tensor_permute reorders axes");

    const int shape[3] = {2, 2, 2};
    const int perm[3] = {2, 0, 1};
    const float input[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};
    const float expected[8] = {1.0f, 3.0f, 5.0f, 7.0f, 2.0f, 4.0f, 6.0f, 8.0f};
    float output[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_permute(3, shape, input, perm, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_permute status");
    ASSERT_EQ_FLT(output[0], expected[0], 1e-6f, "fb_tensor_permute output[0]");
    ASSERT_EQ_FLT(output[1], expected[1], 1e-6f, "fb_tensor_permute output[1]");
    ASSERT_EQ_FLT(output[2], expected[2], 1e-6f, "fb_tensor_permute output[2]");
    ASSERT_EQ_FLT(output[3], expected[3], 1e-6f, "fb_tensor_permute output[3]");
    ASSERT_EQ_FLT(output[4], expected[4], 1e-6f, "fb_tensor_permute output[4]");
    ASSERT_EQ_FLT(output[5], expected[5], 1e-6f, "fb_tensor_permute output[5]");
    ASSERT_EQ_FLT(output[6], expected[6], 1e-6f, "fb_tensor_permute output[6]");
    ASSERT_EQ_FLT(output[7], expected[7], 1e-6f, "fb_tensor_permute output[7]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_permute_rejects_invalid_args();
    test_fb_tensor_permute_reorders_axes();
    print_test_summary("fb_tensor_permute basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}