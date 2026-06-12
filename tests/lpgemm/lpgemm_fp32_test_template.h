#include "test_common.h"

#if defined(LPGEMM_LABEL) && defined(LPGEMM_CALL)

static void test_lpgemm_fp32_rejects_invalid_args(void) {
    TEST_CASE(LPGEMM_LABEL " rejects invalid arguments");

    float a[1] = {1.0f};
    float b[1] = {1.0f};
    float c[1] = {0.0f};

    ASSERT_EQ_INT((int)LPGEMM_CALL(0, 1, 1, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)LPGEMM_CALL(1, 1, 1, 1.0f, NULL, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_LABEL " null-a status");
}

static void test_lpgemm_fp32_identity_numeric(void) {
    TEST_CASE(LPGEMM_LABEL " identity multiply");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float expected[4] = {5.0f, 6.0f, 7.0f, 8.0f};

    ASSERT_EQ_INT((int)LPGEMM_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_SUCCESS,
                  LPGEMM_LABEL " identity status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), LPGEMM_LABEL " identity result");
}

static void test_lpgemm_fp32_alpha_beta(void) {
    TEST_CASE(LPGEMM_LABEL " alpha beta accumulation");

    float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float b[4] = {3.0f, 0.0f, 0.0f, 3.0f};
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float expected[4] = {7.0f, 1.0f, 1.0f, 7.0f};

    ASSERT_EQ_INT((int)LPGEMM_CALL(2, 2, 2, 2.0f, a, b, 1.0f, c), (int)FB_STATUS_SUCCESS,
                  LPGEMM_LABEL " alpha beta status");
    ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0e-4f), LPGEMM_LABEL " alpha beta result");
}

int main(void) {
    TEST_SUITE(LPGEMM_LABEL "_basic");
    test_lpgemm_fp32_rejects_invalid_args();
    test_lpgemm_fp32_identity_numeric();
    test_lpgemm_fp32_alpha_beta();
    print_test_summary(LPGEMM_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif