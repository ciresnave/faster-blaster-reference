#include <math.h>

#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_BINARY_EQUIV_LABEL) && defined(VMATH_BINARY_EQUIV_CALL) && defined(VMATH_BINARY_EQUIV_REF_CALL) && \
    defined(VMATH_BINARY_EQUIV_INPUT_A) && defined(VMATH_BINARY_EQUIV_INPUT_B) && defined(VMATH_BINARY_EQUIV_TOL)

static void test_vmath_binary_equiv_zero_length(void) {
    TEST_CASE(VMATH_BINARY_EQUIV_LABEL " zero-length no-op");

    const float a[1] = {1.5f};
    const float b[1] = {2.0f};
    float y_call[1] = {321.0f};
    float y_ref[1] = {321.0f};

    VMATH_BINARY_EQUIV_CALL(0, a, b, y_call);
    VMATH_BINARY_EQUIV_REF_CALL(0, a, b, y_ref);

    ASSERT_EQ_FLT(y_call[0], 321.0f, 0.0f, VMATH_BINARY_EQUIV_LABEL " call zero-length result");
    ASSERT_EQ_FLT(y_ref[0], 321.0f, 0.0f, VMATH_BINARY_EQUIV_LABEL " ref zero-length result");
}

static void test_vmath_binary_equiv_numeric(void) {
    TEST_CASE(VMATH_BINARY_EQUIV_LABEL " matches alias");

    const float a[3] = {VMATH_BINARY_EQUIV_INPUT_A};
    const float b[3] = {VMATH_BINARY_EQUIV_INPUT_B};
    float y_call[3] = {0.0f, 0.0f, 0.0f};
    float y_ref[3] = {0.0f, 0.0f, 0.0f};

    VMATH_BINARY_EQUIV_CALL(3, a, b, y_call);
    VMATH_BINARY_EQUIV_REF_CALL(3, a, b, y_ref);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_FLT(y_call[index], y_ref[index], VMATH_BINARY_EQUIV_TOL,
                      VMATH_BINARY_EQUIV_LABEL " element matches alias result");
    }
}

static void test_vmath_binary_equiv_special_values(void) {
    TEST_CASE(VMATH_BINARY_EQUIV_LABEL " special values");

    const float a[3] = {NAN, INFINITY, -0.0f};
    const float b[3] = {1.0f, 2.0f, 3.0f};
    float y_call[3] = {0.0f, 0.0f, 0.0f};
    float y_ref[3] = {0.0f, 0.0f, 0.0f};

    VMATH_BINARY_EQUIV_CALL(3, a, b, y_call);
    VMATH_BINARY_EQUIV_REF_CALL(3, a, b, y_ref);

    for (int index = 0; index < 3; index++) {
        if (isnan(y_ref[index])) {
            ASSERT_TRUE(isnan(y_call[index]), VMATH_BINARY_EQUIV_LABEL " preserves NaN classification");
        } else if (isinf(y_ref[index])) {
            ASSERT_TRUE(isinf(y_call[index]), VMATH_BINARY_EQUIV_LABEL " preserves infinity classification");
            ASSERT_EQ_INT(signbit(y_call[index]) ? 1 : 0, signbit(y_ref[index]) ? 1 : 0,
                          VMATH_BINARY_EQUIV_LABEL " preserves infinity sign");
        } else {
            ASSERT_EQ_FLT(y_call[index], y_ref[index], VMATH_BINARY_EQUIV_TOL,
                          VMATH_BINARY_EQUIV_LABEL " preserves finite special-case result");
        }
    }
}

int main(void) {
    TEST_SUITE(VMATH_BINARY_EQUIV_LABEL "_basic");
    test_vmath_binary_equiv_zero_length();
    test_vmath_binary_equiv_numeric();
    test_vmath_binary_equiv_special_values();
    print_test_summary(VMATH_BINARY_EQUIV_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif