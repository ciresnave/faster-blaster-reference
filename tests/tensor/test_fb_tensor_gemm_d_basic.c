#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_gemm_d_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_gemm_d basic");
    TEST_CASE("fb_tensor_gemm_d rejects invalid arguments");

    const double a[4] = {1.0, 2.0, 3.0, 4.0};
    const double b[4] = {5.0, 6.0, 7.0, 8.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_gemm_d(2, 2, 2, 1.0, NULL, b, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_gemm_d rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_gemm_d(2, 2, 2, 1.0, a, NULL, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_gemm_d rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_gemm_d(2, 2, 2, 1.0, a, b, 0.0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_gemm_d rejects null C");
}

static void test_fb_tensor_gemm_d_applies_alpha_and_beta(void) {
    TEST_CASE("fb_tensor_gemm_d computes a tiny row-major GEMM");

    const double a[6] = {
        1.0, 2.0,
        3.0, 4.0,
        5.0, 6.0
    };
    const double b[4] = {
        7.0, 8.0,
        9.0, 10.0
    };
    double c[6] = {
        1.0, 1.0,
        1.0, 1.0,
        1.0, 1.0
    };

    ASSERT_EQ_INT((int)fb_tensor_gemm_d(3, 2, 2, 0.5, a, b, 2.0, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_gemm_d status");
    ASSERT_EQ_DBL(c[0], 14.5, 1e-12, "fb_tensor_gemm_d c[0]");
    ASSERT_EQ_DBL(c[1], 16.0, 1e-12, "fb_tensor_gemm_d c[1]");
    ASSERT_EQ_DBL(c[2], 30.5, 1e-12, "fb_tensor_gemm_d c[2]");
    ASSERT_EQ_DBL(c[3], 34.0, 1e-12, "fb_tensor_gemm_d c[3]");
    ASSERT_EQ_DBL(c[4], 46.5, 1e-12, "fb_tensor_gemm_d c[4]");
    ASSERT_EQ_DBL(c[5], 52.0, 1e-12, "fb_tensor_gemm_d c[5]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_gemm_d_rejects_invalid_arguments();
    test_fb_tensor_gemm_d_applies_alpha_and_beta();
    print_test_summary("fb_tensor_gemm_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}