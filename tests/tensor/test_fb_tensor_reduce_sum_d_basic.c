#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_reduce_sum_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_reduce_sum_d basic");
    TEST_CASE("fb_tensor_reduce_sum_d rejects invalid arguments");

    const int shape[2] = {2, 3};
    const int valid_axes[1] = {1};
    const int invalid_axes[1] = {2};
    const double input[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double output[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_reduce_sum_d(2, shape, NULL, 1, valid_axes, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reduce_sum_d rejects null input");
    ASSERT_EQ_INT((int)fb_tensor_reduce_sum_d(2, shape, input, 1, valid_axes, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reduce_sum_d rejects null output");
    ASSERT_EQ_INT((int)fb_tensor_reduce_sum_d(2, shape, input, 1, invalid_axes, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reduce_sum_d rejects invalid axis");
}

static void test_fb_tensor_reduce_sum_d_reduces_rows(void) {
    TEST_CASE("fb_tensor_reduce_sum_d reduces a matrix axis");

    const int shape[2] = {2, 3};
    const int axes[1] = {1};
    const double input[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double output[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_reduce_sum_d(2, shape, input, 1, axes, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_reduce_sum_d status");
    ASSERT_EQ_DBL(output[0], 6.0, 1e-12, "fb_tensor_reduce_sum_d output[0]");
    ASSERT_EQ_DBL(output[1], 15.0, 1e-12, "fb_tensor_reduce_sum_d output[1]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_reduce_sum_d_rejects_invalid_args();
    test_fb_tensor_reduce_sum_d_reduces_rows();
    print_test_summary("fb_tensor_reduce_sum_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}