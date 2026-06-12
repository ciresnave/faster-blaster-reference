#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_COMPLEX_FLOAT_UNARY_LABEL) && defined(VMATH_COMPLEX_FLOAT_UNARY_CALL) &&                             \
    defined(VMATH_COMPLEX_FLOAT_UNARY_REF) && defined(VMATH_COMPLEX_FLOAT_UNARY_INPUTS) &&                             \
    defined(VMATH_COMPLEX_FLOAT_UNARY_TOL)

#ifndef VMATH_COMPLEX_FLOAT_UNARY_SPECIAL_INPUTS
#define VMATH_COMPLEX_FLOAT_UNARY_SPECIAL_INPUTS csetf(NAN, 0.0f), csetf(INFINITY, 1.0f), csetf(-0.0f, -0.0f)
#endif

static void assert_vmath_complex_float_component(float actual, float expected, float tol) {
    if (isnan(expected)) {
        ASSERT_TRUE(isnan(actual), "complex float component preserves NaN classification");
    } else if (isinf(expected)) {
        ASSERT_TRUE(isinf(actual), "complex float component preserves infinity classification");
        ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                      "complex float component preserves infinity sign");
    } else {
        ASSERT_EQ_FLT(actual, expected, tol, "complex float component matches reference");
        if (expected == 0.0f) {
            ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                          "complex float zero component preserves sign");
        }
    }
}

static void assert_vmath_complex_float_close(float _Complex actual, float _Complex expected, float tol) {
    assert_vmath_complex_float_component(crealf(actual), crealf(expected), tol);
    assert_vmath_complex_float_component(cimagf(actual), cimagf(expected), tol);
}

static void test_vmath_complex_float_unary_zero_length(void) {
    TEST_CASE(VMATH_COMPLEX_FLOAT_UNARY_LABEL " zero-length no-op");

    const float _Complex x[1] = {csetf(0.25f, -0.5f)};
    float _Complex y[1] = {csetf(123.0f, -321.0f)};

    VMATH_COMPLEX_FLOAT_UNARY_CALL(0, x, y);

    ASSERT_EQ_FLT(crealf(y[0]), 123.0f, 0.0f, VMATH_COMPLEX_FLOAT_UNARY_LABEL " zero-length real");
    ASSERT_EQ_FLT(cimagf(y[0]), -321.0f, 0.0f, VMATH_COMPLEX_FLOAT_UNARY_LABEL " zero-length imag");
}

static void test_vmath_complex_float_unary_numeric(void) {
    TEST_CASE(VMATH_COMPLEX_FLOAT_UNARY_LABEL " numeric values");

    const float _Complex x[3] = {VMATH_COMPLEX_FLOAT_UNARY_INPUTS};
    float _Complex y[3] = {0.0f, 0.0f, 0.0f};

    VMATH_COMPLEX_FLOAT_UNARY_CALL(3, x, y);

    for (int index = 0; index < 3; index++) {
        const float _Complex expected = VMATH_COMPLEX_FLOAT_UNARY_REF(x[index]);
        assert_vmath_complex_float_close(y[index], expected, VMATH_COMPLEX_FLOAT_UNARY_TOL);
    }
}

static void test_vmath_complex_float_unary_special_values(void) {
    TEST_CASE(VMATH_COMPLEX_FLOAT_UNARY_LABEL " special values");

    const float _Complex x[3] = {VMATH_COMPLEX_FLOAT_UNARY_SPECIAL_INPUTS};
    float _Complex y[3] = {0.0f, 0.0f, 0.0f};

    VMATH_COMPLEX_FLOAT_UNARY_CALL(3, x, y);

    for (int index = 0; index < 3; index++) {
        const float _Complex expected = VMATH_COMPLEX_FLOAT_UNARY_REF(x[index]);
        assert_vmath_complex_float_close(y[index], expected, VMATH_COMPLEX_FLOAT_UNARY_TOL);
    }
}

int main(void) {
    TEST_SUITE(VMATH_COMPLEX_FLOAT_UNARY_LABEL "_basic");
    test_vmath_complex_float_unary_zero_length();
    test_vmath_complex_float_unary_numeric();
    test_vmath_complex_float_unary_special_values();
    print_test_summary(VMATH_COMPLEX_FLOAT_UNARY_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif
