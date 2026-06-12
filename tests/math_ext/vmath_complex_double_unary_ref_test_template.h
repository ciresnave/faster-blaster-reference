#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_COMPLEX_DOUBLE_UNARY_LABEL) && defined(VMATH_COMPLEX_DOUBLE_UNARY_CALL) &&                           \
    defined(VMATH_COMPLEX_DOUBLE_UNARY_REF) && defined(VMATH_COMPLEX_DOUBLE_UNARY_INPUTS) &&                           \
    defined(VMATH_COMPLEX_DOUBLE_UNARY_TOL)

#ifndef VMATH_COMPLEX_DOUBLE_UNARY_SPECIAL_INPUTS
#define VMATH_COMPLEX_DOUBLE_UNARY_SPECIAL_INPUTS cset(NAN, 0.0), cset(INFINITY, 1.0), cset(-0.0, -0.0)
#endif

static void assert_vmath_complex_double_component(double actual, double expected, double tol) {
    if (isnan(expected)) {
        ASSERT_TRUE(isnan(actual), "complex double component preserves NaN classification");
    } else if (isinf(expected)) {
        ASSERT_TRUE(isinf(actual), "complex double component preserves infinity classification");
        ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                      "complex double component preserves infinity sign");
    } else {
        ASSERT_EQ_DBL(actual, expected, tol, "complex double component matches reference");
        if (expected == 0.0) {
            ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                          "complex double zero component preserves sign");
        }
    }
}

static void assert_vmath_complex_double_close(double _Complex actual, double _Complex expected, double tol) {
    assert_vmath_complex_double_component(creal(actual), creal(expected), tol);
    assert_vmath_complex_double_component(cimag(actual), cimag(expected), tol);
}

static void test_vmath_complex_double_unary_zero_length(void) {
    TEST_CASE(VMATH_COMPLEX_DOUBLE_UNARY_LABEL " zero-length no-op");

    const double _Complex x[1] = {cset(0.25, -0.5)};
    double _Complex y[1] = {cset(123.0, -321.0)};

    VMATH_COMPLEX_DOUBLE_UNARY_CALL(0, x, y);

    ASSERT_EQ_DBL(creal(y[0]), 123.0, 0.0, VMATH_COMPLEX_DOUBLE_UNARY_LABEL " zero-length real");
    ASSERT_EQ_DBL(cimag(y[0]), -321.0, 0.0, VMATH_COMPLEX_DOUBLE_UNARY_LABEL " zero-length imag");
}

static void test_vmath_complex_double_unary_numeric(void) {
    TEST_CASE(VMATH_COMPLEX_DOUBLE_UNARY_LABEL " numeric values");

    const double _Complex x[3] = {VMATH_COMPLEX_DOUBLE_UNARY_INPUTS};
    double _Complex y[3] = {0.0, 0.0, 0.0};

    VMATH_COMPLEX_DOUBLE_UNARY_CALL(3, x, y);

    for (int index = 0; index < 3; index++) {
        const double _Complex expected = VMATH_COMPLEX_DOUBLE_UNARY_REF(x[index]);
        assert_vmath_complex_double_close(y[index], expected, VMATH_COMPLEX_DOUBLE_UNARY_TOL);
    }
}

static void test_vmath_complex_double_unary_special_values(void) {
    TEST_CASE(VMATH_COMPLEX_DOUBLE_UNARY_LABEL " special values");

    const double _Complex x[3] = {VMATH_COMPLEX_DOUBLE_UNARY_SPECIAL_INPUTS};
    double _Complex y[3] = {0.0, 0.0, 0.0};

    VMATH_COMPLEX_DOUBLE_UNARY_CALL(3, x, y);

    for (int index = 0; index < 3; index++) {
        const double _Complex expected = VMATH_COMPLEX_DOUBLE_UNARY_REF(x[index]);
        assert_vmath_complex_double_close(y[index], expected, VMATH_COMPLEX_DOUBLE_UNARY_TOL);
    }
}

int main(void) {
    TEST_SUITE(VMATH_COMPLEX_DOUBLE_UNARY_LABEL "_basic");
    test_vmath_complex_double_unary_zero_length();
    test_vmath_complex_double_unary_numeric();
    test_vmath_complex_double_unary_special_values();
    print_test_summary(VMATH_COMPLEX_DOUBLE_UNARY_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif
