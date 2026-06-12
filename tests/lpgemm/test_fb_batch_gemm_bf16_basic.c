#include "fb_lpgemm.h"
#include "lpgemm_test_helpers.h"
#include "test_common.h"


static void test_batch_gemm_bf16_rejects_invalid_args(void) {
    TEST_CASE("fb_batch_gemm_bf16 rejects invalid arguments");

    const void *a[1] = {NULL};
    const void *b[1] = {NULL};
    void *c[1] = {NULL};

    ASSERT_EQ_INT((int)fb_batch_gemm_bf16(0, 1, 1, 1, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_bf16 zero batch status");
    ASSERT_EQ_INT((int)fb_batch_gemm_bf16(1, 1, 1, 1, 1.0f, NULL, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_bf16 null-a status");
}

static void test_batch_gemm_bf16_numeric(void) {
    TEST_CASE("fb_batch_gemm_bf16 computes batched products");

    uint16_t a0[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b0[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(2.0f),
        lpgemm_test_f32_to_bf16(3.0f),
        lpgemm_test_f32_to_bf16(4.0f),
    };
    float c0[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    uint16_t a1[4] = {
        lpgemm_test_f32_to_bf16(2.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(2.0f),
    };
    uint16_t b1[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    float c1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    const void *a[2] = {a0, a1};
    const void *b[2] = {b0, b1};
    void *c[2] = {c0, c1};
    float expected0[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float expected1[4] = {2.0f, 2.0f, 2.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_bf16(2, 2, 2, 2, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_bf16 numeric status");
    ASSERT_TRUE(compare_float_array(c0, expected0, 4, 2.5e-2f), "fb_batch_gemm_bf16 batch0 result");
    ASSERT_TRUE(compare_float_array(c1, expected1, 4, 2.5e-2f), "fb_batch_gemm_bf16 batch1 result");
}

static void test_batch_gemm_bf16_beta_accumulates(void) {
    TEST_CASE("fb_batch_gemm_bf16 applies beta to each batch");

    uint16_t a0[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b0[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    float c0[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    const void *a[1] = {a0};
    const void *b[1] = {b0};
    void *c[1] = {c0};
    float expected[4] = {2.0f, 1.0f, 1.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_batch_gemm_bf16(1, 2, 2, 2, 1.0f, a, b, 1.0f, c), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_bf16 beta status");
    ASSERT_TRUE(compare_float_array(c0, expected, 4, 2.5e-2f), "fb_batch_gemm_bf16 beta result");
}

int main(void) {
    TEST_SUITE("fb_batch_gemm_bf16_basic");
    test_batch_gemm_bf16_rejects_invalid_args();
    test_batch_gemm_bf16_numeric();
    test_batch_gemm_bf16_beta_accumulates();
    print_test_summary("fb_batch_gemm_bf16_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}