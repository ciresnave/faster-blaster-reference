#include "fb_tensor.h"
#include "test_common.h"

#include <math.h>

static void test_fb_einsum_computes_dot_product(void) {
    TEST_CASE("fb_einsum computes a one-dimensional dot product");

    const float A[3] = {1.0f, 2.0f, 3.0f};
    const int shape_A[1] = {3};
    const float B[3] = {4.0f, 5.0f, 6.0f};
    const int shape_B[1] = {3};
    float C[1] = {0.0f};
    const int shape_C[1] = {1};
    const int modes_A[1] = {0};
    const int modes_B[1] = {0};
    const int modes_C[1] = {-1};

    ASSERT_EQ_INT((int)fb_einsum(1, shape_A, A, 1, shape_B, B, 1, shape_C, C, modes_A, modes_B, modes_C),
                  (int)FB_STATUS_SUCCESS,
                  "fb_einsum status");
    ASSERT_TRUE(fabsf(C[0] - 32.0f) < 1e-6f, "fb_einsum dot product equals 32");
}

static void test_fb_einsum_invalid_args(void) {
    TEST_CASE("fb_einsum rejects invalid arguments propagated from tensor contraction");

    const int shape_A[1] = {1};
    const float A[1] = {1.0f};
    const int modes[1] = {0};

    ASSERT_EQ_INT((int)fb_einsum(1, shape_A, A, 1, shape_A, A, 1, shape_A, NULL, modes, modes, modes),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_einsum rejects null output");
}

int main(void) {
    TEST_SUITE("fb_einsum basic");
    reset_test_stats();

    test_fb_einsum_computes_dot_product();
    test_fb_einsum_invalid_args();

    print_test_summary("fb_einsum basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}