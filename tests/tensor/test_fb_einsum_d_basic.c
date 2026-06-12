#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_einsum_d_computes_dot_product(void) {
    TEST_SUITE("fb_einsum_d basic");
    TEST_CASE("fb_einsum_d computes a one-dimensional dot product");

    const double A[3] = {1.0, 2.0, 3.0};
    const int shape_A[1] = {3};
    const double B[3] = {4.0, 5.0, 6.0};
    const int shape_B[1] = {3};
    double C[1] = {0.0};
    const int shape_C[1] = {1};
    const int modes_A[1] = {0};
    const int modes_B[1] = {0};
    const int modes_C[1] = {-1};

    ASSERT_EQ_INT((int)fb_einsum_d(1, shape_A, A, 1, shape_B, B, 1, shape_C, C, modes_A, modes_B, modes_C),
                  (int)FB_STATUS_SUCCESS, "fb_einsum_d status");
    ASSERT_TRUE(fabs(C[0] - 32.0) < 1e-9, "fb_einsum_d dot product equals 32");
}

int main(void) {
    reset_test_stats();
    test_fb_einsum_d_computes_dot_product();
    print_test_summary("fb_einsum_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}