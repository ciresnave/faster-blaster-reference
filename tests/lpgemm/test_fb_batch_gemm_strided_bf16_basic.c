#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"
#include "test_common.h"


static void test_batch_gemm_strided_bf16_rejects_invalid_args(void) {
    TEST_CASE("fb_batch_gemm_strided_bf16 rejects invalid arguments");

    uint16_t a[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    uint16_t b[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    float c[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_bf16(0, 1, 1, 1, 1.0f, a, 1, b, 1, 0.0f, c, 1), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_strided_bf16 zero batch status");
    ASSERT_EQ_INT((int)fb_batch_gemm_strided_bf16(1, 1, 1, 1, 1.0f, NULL, 1, b, 1, 0.0f, c, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_batch_gemm_strided_bf16 null-a status");
}

static void test_batch_gemm_strided_bf16_numeric(void) {
    TEST_CASE("fb_batch_gemm_strided_bf16 computes strided products");

    uint16_t a[8] = {
        lpgemm_test_f32_to_bf16(1.0f), lpgemm_test_f32_to_bf16(0.0f), lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f), lpgemm_test_f32_to_bf16(2.0f), lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f), lpgemm_test_f32_to_bf16(2.0f),
    };
    uint16_t b[8] = {
        lpgemm_test_f32_to_bf16(1.0f), lpgemm_test_f32_to_bf16(2.0f), lpgemm_test_f32_to_bf16(3.0f),
        lpgemm_test_f32_to_bf16(4.0f), lpgemm_test_f32_to_bf16(1.0f), lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f), lpgemm_test_f32_to_bf16(1.0f),
    };
    float c[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float expected0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float expected1[4] = {2.0f, 2.0f, 2.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_bf16(2, 2, 2, 2, 1.0f, a, 4, b, 4, 0.0f, c, 4), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_strided_bf16 numeric status");
    ASSERT_TRUE(compare_float_array(c, expected0, 4, 2.5e-2f), "fb_batch_gemm_strided_bf16 batch0 result");
    ASSERT_TRUE(compare_float_array(c + 4, expected1, 4, 2.5e-2f), "fb_batch_gemm_strided_bf16 batch1 result");
}

static void test_batch_gemm_strided_bf16_beta_accumulates(void) {
    TEST_CASE("fb_batch_gemm_strided_bf16 applies beta to each stride");

    uint16_t a[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float expected[4] = {2.0f, 1.0f, 1.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_bf16(1, 2, 2, 2, 1.0f, a, 4, b, 4, 1.0f, c, 4), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_strided_bf16 beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 2.5e-2f), "fb_batch_gemm_strided_bf16 beta result");
}

int main(void) {
    TEST_SUITE("fb_batch_gemm_strided_bf16_basic");
    test_batch_gemm_strided_bf16_rejects_invalid_args();
    test_batch_gemm_strided_bf16_numeric();
    test_batch_gemm_strided_bf16_beta_accumulates();
    print_test_summary("fb_batch_gemm_strided_bf16_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}