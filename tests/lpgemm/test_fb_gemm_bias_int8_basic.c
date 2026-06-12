#include "fb_lpgemm.h"
#include "test_common.h"

#include <stdint.h>

static void test_gemm_bias_int8_rejects_invalid_args(void) {
    TEST_CASE("fb_gemm_bias_int8 rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t c[1] = {0};
    int32_t bias[1] = {0};

    ASSERT_EQ_INT((int)fb_gemm_bias_int8(0, 1, 1, 1.0f, a, b, 0.0f, c, bias), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_bias_int8 zero-dimension status");
    ASSERT_EQ_INT((int)fb_gemm_bias_int8(1, 1, 1, 1.0f, NULL, b, 0.0f, c, bias), (int)FB_STATUS_INVALID_ARG,
                  "fb_gemm_bias_int8 null-a status");
}

static void test_gemm_bias_int8_adds_bias(void) {
    TEST_CASE("fb_gemm_bias_int8 adds column bias");

    int8_t a[4] = {1, 0, 0, 1};
    int8_t b[4] = {2, 0, 0, 3};
    int32_t c[4] = {0, 0, 0, 0};
    int32_t bias[2] = {1, 2};

    ASSERT_EQ_INT((int)fb_gemm_bias_int8(2, 2, 2, 1.0f, a, b, 0.0f, c, bias), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_bias_int8 numeric status");
    ASSERT_EQ_INT(c[0], 3, "fb_gemm_bias_int8 c00");
    ASSERT_EQ_INT(c[1], 2, "fb_gemm_bias_int8 c01");
    ASSERT_EQ_INT(c[2], 1, "fb_gemm_bias_int8 c10");
    ASSERT_EQ_INT(c[3], 5, "fb_gemm_bias_int8 c11");
}

static void test_gemm_bias_int8_beta_accumulates(void) {
    TEST_CASE("fb_gemm_bias_int8 applies beta before bias");

    int8_t a[4] = {1, 0, 0, 1};
    int8_t b[4] = {1, 0, 0, 1};
    int32_t c[4] = {1, 1, 1, 1};
    int32_t bias[2] = {1, 2};

    ASSERT_EQ_INT((int)fb_gemm_bias_int8(2, 2, 2, 1.0f, a, b, 1.0f, c, bias), (int)FB_STATUS_SUCCESS,
                  "fb_gemm_bias_int8 beta status");
    ASSERT_EQ_INT(c[0], 3, "fb_gemm_bias_int8 beta c00");
    ASSERT_EQ_INT(c[1], 3, "fb_gemm_bias_int8 beta c01");
    ASSERT_EQ_INT(c[2], 2, "fb_gemm_bias_int8 beta c10");
    ASSERT_EQ_INT(c[3], 4, "fb_gemm_bias_int8 beta c11");
}

int main(void) {
    TEST_SUITE("fb_gemm_bias_int8_basic");
    test_gemm_bias_int8_rejects_invalid_args();
    test_gemm_bias_int8_adds_bias();
    test_gemm_bias_int8_beta_accumulates();
    print_test_summary("fb_gemm_bias_int8_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}