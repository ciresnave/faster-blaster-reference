#include "fb_lpgemm.h"
#include "test_common.h"

#include <stdint.h>

static void test_batch_gemm_int8_rejects_invalid_args(void) {
    TEST_CASE("fb_batch_gemm_int8 rejects invalid arguments");

    const int8_t *a[1] = {NULL};
    const int8_t *b[1] = {NULL};
    int32_t *c[1] = {NULL};

    ASSERT_EQ_INT((int)fb_batch_gemm_int8(0, 1, 1, 1, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_int8 zero batch status");
    ASSERT_EQ_INT((int)fb_batch_gemm_int8(1, 1, 1, 1, 1.0f, NULL, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_int8 null-a status");
}

static void test_batch_gemm_int8_numeric(void) {
    TEST_CASE("fb_batch_gemm_int8 computes batched products");

    int8_t a0[4] = {1, 0, 0, 1};
    int8_t b0[4] = {1, 2, 3, 4};
    int32_t c0[4] = {0, 0, 0, 0};
    int8_t a1[4] = {2, 0, 0, 2};
    int8_t b1[4] = {1, 1, 1, 1};
    int32_t c1[4] = {0, 0, 0, 0};
    const int8_t *a[2] = {a0, a1};
    const int8_t *b[2] = {b0, b1};
    int32_t *c[2] = {c0, c1};

    ASSERT_EQ_INT((int)fb_batch_gemm_int8(2, 2, 2, 2, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_int8 numeric status");
    ASSERT_EQ_INT(c0[0], 1, "fb_batch_gemm_int8 batch0 c00");
    ASSERT_EQ_INT(c0[1], 2, "fb_batch_gemm_int8 batch0 c01");
    ASSERT_EQ_INT(c0[2], 3, "fb_batch_gemm_int8 batch0 c10");
    ASSERT_EQ_INT(c0[3], 4, "fb_batch_gemm_int8 batch0 c11");
    ASSERT_EQ_INT(c1[0], 2, "fb_batch_gemm_int8 batch1 c00");
    ASSERT_EQ_INT(c1[1], 2, "fb_batch_gemm_int8 batch1 c01");
    ASSERT_EQ_INT(c1[2], 2, "fb_batch_gemm_int8 batch1 c10");
    ASSERT_EQ_INT(c1[3], 2, "fb_batch_gemm_int8 batch1 c11");
}

static void test_batch_gemm_int8_beta_accumulates(void) {
    TEST_CASE("fb_batch_gemm_int8 applies beta to each batch");

    int8_t a0[4] = {1, 0, 0, 1};
    int8_t b0[4] = {1, 0, 0, 1};
    int32_t c0[4] = {1, 1, 1, 1};
    const int8_t *a[1] = {a0};
    const int8_t *b[1] = {b0};
    int32_t *c[1] = {c0};

    ASSERT_EQ_INT((int)fb_batch_gemm_int8(1, 2, 2, 2, 1.0f, a, b, 1.0f, c), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_int8 beta status");
    ASSERT_EQ_INT(c0[0], 2, "fb_batch_gemm_int8 beta c00");
    ASSERT_EQ_INT(c0[1], 1, "fb_batch_gemm_int8 beta c01");
    ASSERT_EQ_INT(c0[2], 1, "fb_batch_gemm_int8 beta c10");
    ASSERT_EQ_INT(c0[3], 2, "fb_batch_gemm_int8 beta c11");
}

int main(void) {
    TEST_SUITE("fb_batch_gemm_int8_basic");
    test_batch_gemm_int8_rejects_invalid_args();
    test_batch_gemm_int8_numeric();
    test_batch_gemm_int8_beta_accumulates();
    print_test_summary("fb_batch_gemm_int8_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}