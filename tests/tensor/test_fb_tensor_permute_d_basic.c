#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_permute_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_permute_d basic");
    TEST_CASE("fb_tensor_permute_d rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const int perm[3] = {2, 0, 1};
    const double input[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    double output[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_permute_d(3, shape, NULL, perm, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_permute_d rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_permute_d(3, shape, input, NULL, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_permute_d rejects null permutation");
    ASSERT_EQ_INT((int)fb_tensor_permute_d(3, shape, input, perm, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_permute_d rejects null output");
}

static void test_fb_tensor_permute_d_reorders_axes(void) {
    TEST_CASE("fb_tensor_permute_d reorders axes");

    const int shape[3] = {2, 2, 2};
    const int perm[3] = {2, 0, 1};
    const double input[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    const double expected[8] = {1.0, 3.0, 5.0, 7.0, 2.0, 4.0, 6.0, 8.0};
    double output[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_permute_d(3, shape, input, perm, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_permute_d status");
    ASSERT_EQ_DBL(output[0], expected[0], 1e-12, "fb_tensor_permute_d output[0]");
    ASSERT_EQ_DBL(output[1], expected[1], 1e-12, "fb_tensor_permute_d output[1]");
    ASSERT_EQ_DBL(output[2], expected[2], 1e-12, "fb_tensor_permute_d output[2]");
    ASSERT_EQ_DBL(output[3], expected[3], 1e-12, "fb_tensor_permute_d output[3]");
    ASSERT_EQ_DBL(output[4], expected[4], 1e-12, "fb_tensor_permute_d output[4]");
    ASSERT_EQ_DBL(output[5], expected[5], 1e-12, "fb_tensor_permute_d output[5]");
    ASSERT_EQ_DBL(output[6], expected[6], 1e-12, "fb_tensor_permute_d output[6]");
    ASSERT_EQ_DBL(output[7], expected[7], 1e-12, "fb_tensor_permute_d output[7]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_permute_d_rejects_invalid_args();
    test_fb_tensor_permute_d_reorders_axes();
    print_test_summary("fb_tensor_permute_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}