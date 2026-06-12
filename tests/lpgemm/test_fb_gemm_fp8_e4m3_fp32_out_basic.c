#include "fb_lpgemm.h"
#include "test_common.h"

static void test_gemm_fp8_e4m3_fp32_out_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_fp8_e4m3_fp32_out rejects invalid arguments");

    float a[1] = {1.0F};
    float b[1] = {1.0F};
    float c[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_gemm_fp8_e4m3_fp32_out(0, 1, 1, a, b, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_fp8_e4m3_fp32_out zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_fp8_e4m3_fp32_out(1, 1, 1, NULL, b, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_fp8_e4m3_fp32_out null-a status");
}

static void test_gemm_fp8_e4m3_fp32_out_identity_numeric(void) {
    TEST_CASE("fb_gemm_fp8_e4m3_fp32_out computes identity product");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float expected[4] = {5.0F, 6.0F, 7.0F, 8.0F};

    ASSERT_EQ_INT((int)fb_gemm_fp8_e4m3_fp32_out(2, 2, 2, a, b, c), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fp8_e4m3_fp32_out numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_fp8_e4m3_fp32_out numeric result");
}

static void test_gemm_fp8_e4m3_fp32_out_overwrites_existing_output(void) {
    TEST_CASE("fb_gemm_fp8_e4m3_fp32_out overwrites prior output");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {3.0F, 0.0F, 0.0F, 4.0F};
    float c[4] = {9.0F, 9.0F, 9.0F, 9.0F};
    float expected[4] = {3.0F, 0.0F, 0.0F, 4.0F};

    ASSERT_EQ_INT((int)fb_gemm_fp8_e4m3_fp32_out(2, 2, 2, a, b, c), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_fp8_e4m3_fp32_out overwrite status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4F), "fb_gemm_fp8_e4m3_fp32_out overwrite result");
}

int main(void) {
    TEST_SUITE("fb_gemm_fp8_e4m3_fp32_out_basic");
    test_gemm_fp8_e4m3_fp32_out_rejects_invalid_args();
    test_gemm_fp8_e4m3_fp32_out_identity_numeric();
    test_gemm_fp8_e4m3_fp32_out_overwrites_existing_output();
    print_test_summary("fb_gemm_fp8_e4m3_fp32_out_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}