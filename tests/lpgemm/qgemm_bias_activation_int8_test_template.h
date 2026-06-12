#include "test_common.h"

#include <stdint.h>

#if defined(QGEMM_BIAS_ACT_LABEL) && defined(QGEMM_BIAS_ACT_FN) && defined(QGEMM_BIAS_ACT_EXPECT)

static void test_qgemm_bias_act_rejects_invalid_args(void) {
    TEST_CASE(QGEMM_BIAS_ACT_LABEL " rejects invalid arguments");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t bias[1] = {0};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)QGEMM_BIAS_ACT_FN(0, 1, 1, a, b, bias, c, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  QGEMM_BIAS_ACT_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)QGEMM_BIAS_ACT_FN(1, 1, 1, NULL, b, bias, c, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  QGEMM_BIAS_ACT_LABEL " null-a status");
}

static void test_qgemm_bias_act_rejects_null_bias(void) {
    TEST_CASE(QGEMM_BIAS_ACT_LABEL " rejects null bias");

    int8_t a[1] = {1};
    int8_t b[1] = {1};
    int32_t c[1] = {0};

    ASSERT_EQ_INT((int)QGEMM_BIAS_ACT_FN(1, 1, 1, a, b, NULL, c, 1.0f), (int)FB_STATUS_INVALID_ARG,
                  QGEMM_BIAS_ACT_LABEL " null-bias status");
}

static void test_qgemm_bias_act_numeric(void) {
    TEST_CASE(QGEMM_BIAS_ACT_LABEL " activation output");

    int8_t a[4] = {1, 0, 0, 1};
    int8_t b[4] = {-2, 0, 0, 3};
    int32_t bias[2] = {1, 1};
    int32_t c[4] = {0, 0, 0, 0};
    int32_t expected[4] = {
        QGEMM_BIAS_ACT_EXPECT(-1.0f),
        QGEMM_BIAS_ACT_EXPECT(1.0f),
        QGEMM_BIAS_ACT_EXPECT(1.0f),
        QGEMM_BIAS_ACT_EXPECT(4.0f),
    };

    ASSERT_EQ_INT((int)QGEMM_BIAS_ACT_FN(2, 2, 2, a, b, bias, c, 1.0f), (int)FB_STATUS_SUCCESS,
                  QGEMM_BIAS_ACT_LABEL " numeric status");
    ASSERT_EQ_INT(c[0], expected[0], QGEMM_BIAS_ACT_LABEL " c00");
    ASSERT_EQ_INT(c[1], expected[1], QGEMM_BIAS_ACT_LABEL " c01");
    ASSERT_EQ_INT(c[2], expected[2], QGEMM_BIAS_ACT_LABEL " c10");
    ASSERT_EQ_INT(c[3], expected[3], QGEMM_BIAS_ACT_LABEL " c11");
}

int main(void) {
    TEST_SUITE(QGEMM_BIAS_ACT_LABEL "_basic");
    test_qgemm_bias_act_rejects_invalid_args();
    test_qgemm_bias_act_rejects_null_bias();
    test_qgemm_bias_act_numeric();
    print_test_summary(QGEMM_BIAS_ACT_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif