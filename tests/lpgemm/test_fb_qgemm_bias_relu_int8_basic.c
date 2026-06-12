#include "fb_lpgemm.h"
#include "test_common.h"

#include <stdint.h>

static void test_fb_qgemm_bias_relu_int8_rejects_invalid_args(void) {
    TEST_CASE("fb_qgemm_bias_relu_int8 rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t bias[1] = {0};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(0, 1, 1, a, b, bias, c, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_bias_relu_int8 zero-dimension status");
    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(1, 1, 1, NULL, b, bias, c, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_bias_relu_int8 null-a status");
    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(1, 1, 1, a, NULL, bias, c, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_bias_relu_int8 null-b status");
    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(1, 1, 1, a, b, NULL, c, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_bias_relu_int8 null-bias status");
    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(1, 1, 1, a, b, bias, NULL, 1.0F), (int)FB_STATUS_INVALID_ARG,
                  "fb_qgemm_bias_relu_int8 null-c status");
}

static void test_fb_qgemm_bias_relu_int8_numeric(void) {
    TEST_CASE("fb_qgemm_bias_relu_int8 computes int8 GEMM, adds bias, scales, and applies ReLU");

    int8_t a[4] = {1, 0, 0, 1};
    int8_t b[4] = {-2, 0, 0, 3};
    int32_t bias[2] = {1, 1};
    int32_t c[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(2, 2, 2, a, b, bias, c, 1.0F), (int)FB_STATUS_SUCCESS,
                  "fb_qgemm_bias_relu_int8 numeric status");
    ASSERT_EQ_INT(c[0], 0, "fb_qgemm_bias_relu_int8 c00");
    ASSERT_EQ_INT(c[1], 1, "fb_qgemm_bias_relu_int8 c01");
    ASSERT_EQ_INT(c[2], 1, "fb_qgemm_bias_relu_int8 c10");
    ASSERT_EQ_INT(c[3], 4, "fb_qgemm_bias_relu_int8 c11");
}

static void test_fb_qgemm_bias_relu_int8_scaling_truncation(void) {
    TEST_CASE("fb_qgemm_bias_relu_int8 truncates positive scaled outputs toward zero after ReLU");

    int8_t a[1] = {2};
    int8_t b[1] = {3};
    int32_t bias[1] = {1};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)fb_qgemm_bias_relu_int8(1, 1, 1, a, b, bias, c, 0.5F), (int)FB_STATUS_SUCCESS,
                  "fb_qgemm_bias_relu_int8 scaled status");
    ASSERT_EQ_INT(c[0], 3, "fb_qgemm_bias_relu_int8 scaled result");
}

int main(void) {
    TEST_SUITE("fb_qgemm_bias_relu_int8_basic");
    test_fb_qgemm_bias_relu_int8_rejects_invalid_args();
    test_fb_qgemm_bias_relu_int8_numeric();
    test_fb_qgemm_bias_relu_int8_scaling_truncation();
    print_test_summary("fb_qgemm_bias_relu_int8_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}