#include "test_common.h"

#include <stdint.h>

#if defined(LPGEMM_INT8_F32_LABEL) && defined(LPGEMM_INT8_TO_F32_CALL)

static void test_lpgemm_int8_f32_rejects_invalid_args(void) {
    TEST_CASE(LPGEMM_INT8_F32_LABEL " rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    float c[1] = {0.0f};

    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_F32_CALL(0, 1, 1, 1.0f, a, b, 0.0f, c, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_INT8_F32_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_F32_CALL(1, 1, 1, 1.0f, NULL, b, 0.0f, c, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_INT8_F32_LABEL " null-a status");
}

static void test_lpgemm_int8_f32_numeric(void) {
    TEST_CASE(LPGEMM_INT8_F32_LABEL " scaled output");

    int8_t a[4] = {2, 0, 0, 2};
    int8_t b[4] = {3, 0, 0, 3};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float expected[4] = {6.0f, 0.0f, 0.0f, 6.0f};

    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_F32_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c, 1.0f), (int)FB_STATUS_SUCCESS,
                  LPGEMM_INT8_F32_LABEL " numeric status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), LPGEMM_INT8_F32_LABEL " numeric result");
}

static void test_lpgemm_int8_f32_scale(void) {
    TEST_CASE(LPGEMM_INT8_F32_LABEL " applies scale");

    int8_t a[4] = {2, 0, 0, 2};
    int8_t b[4] = {3, 0, 0, 3};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float expected[4] = {3.0f, 0.0f, 0.0f, 3.0f};

    ASSERT_EQ_INT((int)LPGEMM_INT8_TO_F32_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c, 0.5f), (int)FB_STATUS_SUCCESS,
                  LPGEMM_INT8_F32_LABEL " scale status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), LPGEMM_INT8_F32_LABEL " scale result");
}

int main(void) {
    TEST_SUITE(LPGEMM_INT8_F32_LABEL "_basic");
    test_lpgemm_int8_f32_rejects_invalid_args();
    test_lpgemm_int8_f32_numeric();
    test_lpgemm_int8_f32_scale();
    print_test_summary(LPGEMM_INT8_F32_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif