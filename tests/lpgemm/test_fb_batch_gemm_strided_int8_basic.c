#include "fb_lpgemm.h"
#include "test_common.h"

#include <stdint.h>

static void test_batch_gemm_strided_int8_rejects_invalid_args(void) {
    TEST_CASE("fb_batch_gemm_strided_int8 rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_int8(0, 1, 1, 1, 1.0f, a, 1, b, 1, 0.0f, c, 1), (int)FB_STATUS_INVALID_ARG,
                  "fb_batch_gemm_strided_int8 zero batch status");
    ASSERT_EQ_INT((int)fb_batch_gemm_strided_int8(1, 1, 1, 1, 1.0f, NULL, 1, b, 1, 0.0f, c, 1),
                  (int)FB_STATUS_INVALID_ARG, "fb_batch_gemm_strided_int8 null-a status");
}

static void test_batch_gemm_strided_int8_numeric(void) {
    TEST_CASE("fb_batch_gemm_strided_int8 computes strided products");

    int8_t a[8] = {1, 0, 0, 1, 2, 0, 0, 2};
    int8_t b[8] = {1, 2, 3, 4, 1, 1, 1, 1};
    int32_t c[8] = {0, 0, 0, 0, 0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_int8(2, 2, 2, 2, 1.0f, a, 4, b, 4, 0.0f, c, 4), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_strided_int8 numeric status");
    ASSERT_EQ_INT(c[0], 1, "fb_batch_gemm_strided_int8 batch0 c00");
    ASSERT_EQ_INT(c[1], 2, "fb_batch_gemm_strided_int8 batch0 c01");
    ASSERT_EQ_INT(c[2], 3, "fb_batch_gemm_strided_int8 batch0 c10");
    ASSERT_EQ_INT(c[3], 4, "fb_batch_gemm_strided_int8 batch0 c11");
    ASSERT_EQ_INT(c[4], 2, "fb_batch_gemm_strided_int8 batch1 c00");
    ASSERT_EQ_INT(c[5], 2, "fb_batch_gemm_strided_int8 batch1 c01");
    ASSERT_EQ_INT(c[6], 2, "fb_batch_gemm_strided_int8 batch1 c10");
    ASSERT_EQ_INT(c[7], 2, "fb_batch_gemm_strided_int8 batch1 c11");
}

static void test_batch_gemm_strided_int8_beta_accumulates(void) {
    TEST_CASE("fb_batch_gemm_strided_int8 applies beta to each stride");

    int8_t a[4] = {1, 0, 0, 1};
    int8_t b[4] = {1, 0, 0, 1};
    int32_t c[4] = {1, 1, 1, 1};

    ASSERT_EQ_INT((int)fb_batch_gemm_strided_int8(1, 2, 2, 2, 1.0f, a, 4, b, 4, 1.0f, c, 4), (int)FB_STATUS_SUCCESS,
                  "fb_batch_gemm_strided_int8 beta status");
    ASSERT_EQ_INT(c[0], 2, "fb_batch_gemm_strided_int8 beta c00");
    ASSERT_EQ_INT(c[1], 1, "fb_batch_gemm_strided_int8 beta c01");
    ASSERT_EQ_INT(c[2], 1, "fb_batch_gemm_strided_int8 beta c10");
    ASSERT_EQ_INT(c[3], 2, "fb_batch_gemm_strided_int8 beta c11");
}

int main(void) {
    TEST_SUITE("fb_batch_gemm_strided_int8_basic");
    test_batch_gemm_strided_int8_rejects_invalid_args();
    test_batch_gemm_strided_int8_numeric();
    test_batch_gemm_strided_int8_beta_accumulates();
    print_test_summary("fb_batch_gemm_strided_int8_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}