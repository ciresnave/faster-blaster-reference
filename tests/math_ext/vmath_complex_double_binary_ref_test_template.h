#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_COMPLEX_DOUBLE_BINARY_LABEL) && defined(VMATH_COMPLEX_DOUBLE_BINARY_CALL) &&                         \
    defined(VMATH_COMPLEX_DOUBLE_BINARY_REF) && defined(VMATH_COMPLEX_DOUBLE_BINARY_INPUT_A) &&                        \
    defined(VMATH_COMPLEX_DOUBLE_BINARY_INPUT_B) && defined(VMATH_COMPLEX_DOUBLE_BINARY_TOL)

static void assert_vmath_complex_double_binary_component(double actual, double expected, double tol) {
    if (isnan(expected)) {
        ASSERT_TRUE(isnan(actual), "complex double binary component preserves NaN classification");
    } else if (isinf(expected)) {
        ASSERT_TRUE(isinf(actual), "complex double binary component preserves infinity classification");
        ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                      "complex double binary component preserves infinity sign");
    } else {
        ASSERT_EQ_DBL(actual, expected, tol, "complex double binary component matches reference");
        if (expected == 0.0) {
            ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                          "complex double binary zero component preserves sign");
        }
    }
}

static void assert_vmath_complex_double_binary_close(double _Complex actual, double _Complex expected, double tol) {
    assert_vmath_complex_double_binary_component(creal(actual), creal(expected), tol);
    assert_vmath_complex_double_binary_component(cimag(actual), cimag(expected), tol);
}

static void test_vmath_complex_double_binary_zero_length(void) {
    TEST_CASE(VMATH_COMPLEX_DOUBLE_BINARY_LABEL " zero-length no-op");

    const double _Complex a[1] = {cset(1.5, 0.5)};
    const double _Complex b[1] = {cset(2.0, -0.25)};
    double _Complex y[1] = {cset(321.0, -123.0)};

    VMATH_COMPLEX_DOUBLE_BINARY_CALL(0, a, b, y);

    ASSERT_EQ_DBL(creal(y[0]), 321.0, 0.0, VMATH_COMPLEX_DOUBLE_BINARY_LABEL " zero-length real");
    ASSERT_EQ_DBL(cimag(y[0]), -123.0, 0.0, VMATH_COMPLEX_DOUBLE_BINARY_LABEL " zero-length imag");
}

static void test_vmath_complex_double_binary_numeric(void) {
    TEST_CASE(VMATH_COMPLEX_DOUBLE_BINARY_LABEL " numeric values");

    const double _Complex a[3] = {VMATH_COMPLEX_DOUBLE_BINARY_INPUT_A};
    const double _Complex b[3] = {VMATH_COMPLEX_DOUBLE_BINARY_INPUT_B};
    double _Complex y[3] = {0.0, 0.0, 0.0};

    VMATH_COMPLEX_DOUBLE_BINARY_CALL(3, a, b, y);

    for (int index = 0; index < 3; index++) {
        const double _Complex expected = VMATH_COMPLEX_DOUBLE_BINARY_REF(a[index], b[index]);
        assert_vmath_complex_double_binary_close(y[index], expected, VMATH_COMPLEX_DOUBLE_BINARY_TOL);
    }
}

static void test_vmath_complex_double_binary_special_values(void) {
    TEST_CASE(VMATH_COMPLEX_DOUBLE_BINARY_LABEL " special values");

    const double _Complex a[3] = {cset(NAN, 0.0), cset(INFINITY, 1.0), cset(-0.0, -0.0)};
    const double _Complex b[3] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0)};
    double _Complex y[3] = {0.0, 0.0, 0.0};

    VMATH_COMPLEX_DOUBLE_BINARY_CALL(3, a, b, y);

    for (int index = 0; index < 3; index++) {
        const double _Complex expected = VMATH_COMPLEX_DOUBLE_BINARY_REF(a[index], b[index]);
        assert_vmath_complex_double_binary_close(y[index], expected, VMATH_COMPLEX_DOUBLE_BINARY_TOL);
    }
}

int main(void) {
    TEST_SUITE(VMATH_COMPLEX_DOUBLE_BINARY_LABEL "_basic");
    test_vmath_complex_double_binary_zero_length();
    test_vmath_complex_double_binary_numeric();
    test_vmath_complex_double_binary_special_values();
    print_test_summary(VMATH_COMPLEX_DOUBLE_BINARY_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif