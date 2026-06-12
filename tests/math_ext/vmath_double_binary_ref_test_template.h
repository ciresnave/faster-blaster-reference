#include <math.h>

#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_DOUBLE_BINARY_LABEL) && defined(VMATH_DOUBLE_BINARY_CALL) && defined(VMATH_DOUBLE_BINARY_REF) &&     \
    defined(VMATH_DOUBLE_BINARY_INPUT_A) && defined(VMATH_DOUBLE_BINARY_INPUT_B) && defined(VMATH_DOUBLE_BINARY_TOL)

static void test_vmath_double_binary_zero_length(void) {
    TEST_CASE(VMATH_DOUBLE_BINARY_LABEL " zero-length no-op");

    const double a[1] = {1.5};
    const double b[1] = {2.0};
    double y[1] = {321.0};

    VMATH_DOUBLE_BINARY_CALL(0, a, b, y);

    ASSERT_EQ_DBL(y[0], 321.0, 0.0, VMATH_DOUBLE_BINARY_LABEL " zero-length result");
}

static void test_vmath_double_binary_numeric(void) {
    TEST_CASE(VMATH_DOUBLE_BINARY_LABEL " numeric values");

    const double a[3] = {VMATH_DOUBLE_BINARY_INPUT_A};
    const double b[3] = {VMATH_DOUBLE_BINARY_INPUT_B};
    double y[3] = {0.0, 0.0, 0.0};

    VMATH_DOUBLE_BINARY_CALL(3, a, b, y);

    for (int index = 0; index < 3; index++) {
        const double expected = VMATH_DOUBLE_BINARY_REF(a[index], b[index]);
        ASSERT_EQ_DBL(y[index], expected, VMATH_DOUBLE_BINARY_TOL, VMATH_DOUBLE_BINARY_LABEL " numeric result");
    }
}

static void test_vmath_double_binary_special_values(void) {
    TEST_CASE(VMATH_DOUBLE_BINARY_LABEL " special values");

    const double a[3] = {NAN, INFINITY, -0.0};
    const double b[3] = {1.0, 2.0, 3.0};
    double y[3] = {0.0, 0.0, 0.0};

    VMATH_DOUBLE_BINARY_CALL(3, a, b, y);

    for (int index = 0; index < 3; index++) {
        const double expected = VMATH_DOUBLE_BINARY_REF(a[index], b[index]);
        if (isnan(expected)) {
            ASSERT_TRUE(isnan(y[index]), VMATH_DOUBLE_BINARY_LABEL " preserves NaN classification");
        } else if (isinf(expected)) {
            ASSERT_TRUE(isinf(y[index]), VMATH_DOUBLE_BINARY_LABEL " preserves infinity classification");
            ASSERT_EQ_INT(signbit(y[index]) ? 1 : 0, signbit(expected) ? 1 : 0,
                          VMATH_DOUBLE_BINARY_LABEL " preserves infinity sign");
        } else {
            ASSERT_EQ_DBL(y[index], expected, VMATH_DOUBLE_BINARY_TOL,
                          VMATH_DOUBLE_BINARY_LABEL " special finite result");
        }
    }
}

int main(void) {
    TEST_SUITE(VMATH_DOUBLE_BINARY_LABEL "_basic");
    test_vmath_double_binary_zero_length();
    test_vmath_double_binary_numeric();
    test_vmath_double_binary_special_values();
    print_test_summary(VMATH_DOUBLE_BINARY_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif