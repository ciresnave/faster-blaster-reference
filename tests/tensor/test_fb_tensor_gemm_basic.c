#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_gemm_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_gemm basic");
    TEST_CASE("fb_tensor_gemm rejects invalid arguments");

    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_gemm(2, 2, 2, 1.0f, NULL, b, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_gemm rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_gemm(2, 2, 2, 1.0f, a, NULL, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_gemm rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_gemm(2, 2, 2, 1.0f, a, b, 0.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_gemm rejects null C");
}

static void test_fb_tensor_gemm_applies_alpha_and_beta(void) {
    TEST_CASE("fb_tensor_gemm computes a tiny row-major GEMM");

    const float a[6] = {
        1.0f, 2.0f,
        3.0f, 4.0f,
        5.0f, 6.0f
    };
    const float b[4] = {
        7.0f, 8.0f,
        9.0f, 10.0f
    };
    float c[6] = {
        1.0f, 1.0f,
        1.0f, 1.0f,
        1.0f, 1.0f
    };

    ASSERT_EQ_INT((int)fb_tensor_gemm(3, 2, 2, 0.5f, a, b, 2.0f, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_gemm status");
    ASSERT_EQ_FLT(c[0], 14.5f, 1e-5f, "fb_tensor_gemm c[0]");
    ASSERT_EQ_FLT(c[1], 16.0f, 1e-5f, "fb_tensor_gemm c[1]");
    ASSERT_EQ_FLT(c[2], 30.5f, 1e-5f, "fb_tensor_gemm c[2]");
    ASSERT_EQ_FLT(c[3], 34.0f, 1e-5f, "fb_tensor_gemm c[3]");
    ASSERT_EQ_FLT(c[4], 46.5f, 1e-5f, "fb_tensor_gemm c[4]");
    ASSERT_EQ_FLT(c[5], 52.0f, 1e-5f, "fb_tensor_gemm c[5]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_gemm_rejects_invalid_arguments();
    test_fb_tensor_gemm_applies_alpha_and_beta();
    print_test_summary("fb_tensor_gemm basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}