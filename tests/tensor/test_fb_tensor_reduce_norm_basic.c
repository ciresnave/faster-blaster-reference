#include "fb_tensor.h"
#include "test_common.h"
#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_reduce_norm_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_reduce_norm basic");
    TEST_CASE("fb_tensor_reduce_norm rejects invalid arguments");

    const int shape[2] = {2, 3};
    const int valid_axes[1] = {1};
    const int invalid_axes[1] = {2};
    const float input[6] = {3.0f, 4.0f, 0.0f, 5.0f, 12.0f, 0.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_reduce_norm(2, shape, NULL, 1, valid_axes, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reduce_norm rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_reduce_norm(2, shape, input, 1, valid_axes, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reduce_norm rejects null output");
    ASSERT_EQ_INT((int)fb_tensor_reduce_norm(2, shape, input, 1, invalid_axes, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reduce_norm rejects invalid axis");
}

static void test_fb_tensor_reduce_norm_reduces_rows(void) {
    TEST_CASE("fb_tensor_reduce_norm computes row L2 norms");

    const int shape[2] = {2, 3};
    const int axes[1] = {1};
    const float input[6] = {3.0f, 4.0f, 0.0f, 5.0f, 12.0f, 0.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_reduce_norm(2, shape, input, 1, axes, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_reduce_norm status");
    ASSERT_EQ_FLT(output[0], 5.0f, 1e-6f, "fb_tensor_reduce_norm output[0]");
    ASSERT_EQ_FLT(output[1], 13.0f, 1e-6f, "fb_tensor_reduce_norm output[1]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_reduce_norm_rejects_invalid_args();
    test_fb_tensor_reduce_norm_reduces_rows();
    print_test_summary("fb_tensor_reduce_norm basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}