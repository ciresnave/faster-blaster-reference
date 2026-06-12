#include "lpgemm_test_helpers.h"
#include "test_common.h"


#if defined(LPGEMM_BF16_BF16_LABEL) && defined(LPGEMM_BF16_TO_BF16_CALL)

static void test_lpgemm_bf16_bf16_rejects_invalid_args(void) {
    TEST_CASE(LPGEMM_BF16_BF16_LABEL " rejects invalid arguments");

    uint16_t a[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    uint16_t b[1] = {lpgemm_test_f32_to_bf16(1.0f)};
    uint16_t c[1] = {0};

    ASSERT_EQ_INT((int)LPGEMM_BF16_TO_BF16_CALL(0, 1, 1, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_BF16_BF16_LABEL " zero-dimension status");
    ASSERT_EQ_INT((int)LPGEMM_BF16_TO_BF16_CALL(1, 1, 1, 1.0f, NULL, b, 0.0f, c), (int)FB_STATUS_INVALID_ARG,
                  LPGEMM_BF16_BF16_LABEL " null-a status");
}

static void test_lpgemm_bf16_bf16_identity_numeric(void) {
    TEST_CASE(LPGEMM_BF16_BF16_LABEL " identity multiply");

    uint16_t a[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(5.0f),
        lpgemm_test_f32_to_bf16(6.0f),
        lpgemm_test_f32_to_bf16(7.0f),
        lpgemm_test_f32_to_bf16(8.0f),
    };
    uint16_t c[4] = {0, 0, 0, 0};
    float expected[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float actual[4];

    ASSERT_EQ_INT((int)LPGEMM_BF16_TO_BF16_CALL(2, 2, 2, 1.0f, a, b, 0.0f, c), (int)FB_STATUS_SUCCESS,
                  LPGEMM_BF16_BF16_LABEL " identity status");
    for (int index = 0; index < 4; index++) {
        actual[index] = lpgemm_test_bf16_to_f32(c[index]);
    }
    ASSERT_TRUE(compare_float_array(actual, expected, 4, 2.5e-2f), LPGEMM_BF16_BF16_LABEL " identity result");
}

static void test_lpgemm_bf16_bf16_alpha_beta(void) {
    TEST_CASE(LPGEMM_BF16_BF16_LABEL " alpha beta accumulation");

    uint16_t a[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    uint16_t b[4] = {
        lpgemm_test_f32_to_bf16(3.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(0.0f),
        lpgemm_test_f32_to_bf16(3.0f),
    };
    uint16_t c[4] = {
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f),
        lpgemm_test_f32_to_bf16(1.0f),
    };
    float expected[4] = {7.0f, 1.0f, 1.0f, 7.0f};
    float actual[4];

    ASSERT_EQ_INT((int)LPGEMM_BF16_TO_BF16_CALL(2, 2, 2, 2.0f, a, b, 1.0f, c), (int)FB_STATUS_SUCCESS,
                  LPGEMM_BF16_BF16_LABEL " alpha beta status");
    for (int index = 0; index < 4; index++) {
        actual[index] = lpgemm_test_bf16_to_f32(c[index]);
    }
    ASSERT_TRUE(compare_float_array(actual, expected, 4, 2.5e-2f), LPGEMM_BF16_BF16_LABEL " alpha beta result");
}

int main(void) {
    TEST_SUITE(LPGEMM_BF16_BF16_LABEL "_basic");
    test_lpgemm_bf16_bf16_rejects_invalid_args();
    test_lpgemm_bf16_bf16_identity_numeric();
    test_lpgemm_bf16_bf16_alpha_beta();
    print_test_summary(LPGEMM_BF16_BF16_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif