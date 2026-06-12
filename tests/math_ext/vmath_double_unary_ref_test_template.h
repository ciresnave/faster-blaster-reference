#include <math.h>

#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_DOUBLE_UNARY_LABEL) && defined(VMATH_DOUBLE_UNARY_CALL) && defined(VMATH_DOUBLE_UNARY_REF) &&        \
    defined(VMATH_DOUBLE_UNARY_INPUTS) && defined(VMATH_DOUBLE_UNARY_TOL)

static void test_vmath_double_unary_zero_length(void) {
    TEST_CASE(VMATH_DOUBLE_UNARY_LABEL " zero-length no-op");

    const double x[1] = {0.25};
    double y[1] = {123.0};

    VMATH_DOUBLE_UNARY_CALL(0, x, y);

    ASSERT_EQ_DBL(y[0], 123.0, 0.0, VMATH_DOUBLE_UNARY_LABEL " zero-length result");
}

static void test_vmath_double_unary_numeric(void) {
    TEST_CASE(VMATH_DOUBLE_UNARY_LABEL " numeric values");

    const double x[3] = {VMATH_DOUBLE_UNARY_INPUTS};
    double y[3] = {0.0, 0.0, 0.0};

    VMATH_DOUBLE_UNARY_CALL(3, x, y);

    for (int index = 0; index < 3; index++) {
        const double expected = VMATH_DOUBLE_UNARY_REF(x[index]);
        ASSERT_EQ_DBL(y[index], expected, VMATH_DOUBLE_UNARY_TOL, VMATH_DOUBLE_UNARY_LABEL " numeric result");
    }
}

static void test_vmath_double_unary_special_values(void) {
    TEST_CASE(VMATH_DOUBLE_UNARY_LABEL " special values");

    const double x[3] = {NAN, INFINITY, -0.0};
    double y[3] = {0.0, 0.0, 0.0};

    VMATH_DOUBLE_UNARY_CALL(3, x, y);

    for (int index = 0; index < 3; index++) {
        const double expected = VMATH_DOUBLE_UNARY_REF(x[index]);
        if (isnan(expected)) {
            ASSERT_TRUE(isnan(y[index]), VMATH_DOUBLE_UNARY_LABEL " preserves NaN classification");
        } else if (isinf(expected)) {
            ASSERT_TRUE(isinf(y[index]), VMATH_DOUBLE_UNARY_LABEL " preserves infinity classification");
            ASSERT_EQ_INT(signbit(y[index]) ? 1 : 0, signbit(expected) ? 1 : 0,
                          VMATH_DOUBLE_UNARY_LABEL " preserves infinity sign");
        } else {
            ASSERT_EQ_DBL(y[index], expected, VMATH_DOUBLE_UNARY_TOL,
                          VMATH_DOUBLE_UNARY_LABEL " special finite result");
        }
    }
}

int main(void) {
    TEST_SUITE(VMATH_DOUBLE_UNARY_LABEL "_basic");
    test_vmath_double_unary_zero_length();
    test_vmath_double_unary_numeric();
    test_vmath_double_unary_special_values();
    print_test_summary(VMATH_DOUBLE_UNARY_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif