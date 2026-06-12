#include "test_common.h"

#include <stdint.h>

#if defined(LPGEMM_INT8_I32_LABEL) && defined(LPGEMM_INT8_TO_I32_CALL)

static void test_lpgemm_int8_i32_rejects_invalid_args(void) {
    TEST_CASE(LPGEMM_INT8_I32_LABEL " rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_I32_CALL(0, 1, 1, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_INT8_I32_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_I32_CALL(1, 1, 1, 1.0f, NULL, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_INT8_I32_LABEL " null-a status");
}

static void test_lpgemm_int8_i32_numeric(void) {
    TEST_CASE(LPGEMM_INT8_I32_LABEL " integer multiply");

    int8_t a[4] = {1, 2, 3, 4};
    int8_t b[4] = {5, 6, 7, 8};
    int32_t c[4] = {0, 0, 0, 0};

    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_I32_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_SUCCESS,
                  LPGEMM_INT8_I32_LABEL " numeric status");
    ASSERT_EQ_INT(c[0], 19, LPGEMM_INT8_I32_LABEL " c00");
    ASSERT_EQ_INT(c[1], 22, LPGEMM_INT8_I32_LABEL " c01");
    ASSERT_EQ_INT(c[2], 43, LPGEMM_INT8_I32_LABEL " c10");
    ASSERT_EQ_INT(c[3], 50, LPGEMM_INT8_I32_LABEL " c11");
}

static void test_lpgemm_int8_i32_alpha_beta(void) {
    TEST_CASE(LPGEMM_INT8_I32_LABEL " alpha beta accumulation");

    int8_t a[4] = {1, 0, 0, 1};
    int8_t b[4] = {3, 0, 0, 3};
    int32_t c[4] = {1, 1, 1, 1};

    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_I32_CALL(2, 2, 2, 2.0f, a, b, 1.0f, c), (int)FB_STATUS_SUCCESS,
                  LPGEMM_INT8_I32_LABEL " alpha beta status");
    ASSERT_EQ_INT(c[0], 7, LPGEMM_INT8_I32_LABEL " alpha beta c00");
    ASSERT_EQ_INT(c[1], 1, LPGEMM_INT8_I32_LABEL " alpha beta c01");
    ASSERT_EQ_INT(c[2], 1, LPGEMM_INT8_I32_LABEL " alpha beta c10");
    ASSERT_EQ_INT(c[3], 7, LPGEMM_INT8_I32_LABEL " alpha beta c11");
}

int main(void) {
    TEST_SUITE(LPGEMM_INT8_I32_LABEL "_basic");
    test_lpgemm_int8_i32_rejects_invalid_args();
    test_lpgemm_int8_i32_numeric();
    test_lpgemm_int8_i32_alpha_beta();
    print_test_summary(LPGEMM_INT8_I32_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif