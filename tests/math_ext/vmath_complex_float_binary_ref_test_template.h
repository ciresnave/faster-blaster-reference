#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_COMPLEX_FLOAT_BINARY_LABEL) && defined(VMATH_COMPLEX_FLOAT_BINARY_CALL) &&                           \
    defined(VMATH_COMPLEX_FLOAT_BINARY_REF) && defined(VMATH_COMPLEX_FLOAT_BINARY_INPUT_A) &&                          \
    defined(VMATH_COMPLEX_FLOAT_BINARY_INPUT_B) && defined(VMATH_COMPLEX_FLOAT_BINARY_TOL)

static void assert_vmath_complex_float_binary_component(float actual, float expected, float tol) {
    if (isnan(expected)) {
        ASSERT_TRUE(isnan(actual), "complex float binary component preserves NaN classification");
    } else if (isinf(expected)) {
        ASSERT_TRUE(isinf(actual), "complex float binary component preserves infinity classification");
        ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                      "complex float binary component preserves infinity sign");
    } else {
        ASSERT_EQ_FLT(actual, expected, tol, "complex float binary component matches reference");
        if (expected == 0.0f) {
            ASSERT_EQ_INT(__builtin_signbit(actual) ? 1 : 0, __builtin_signbit(expected) ? 1 : 0,
                          "complex float binary zero component preserves sign");
        }
    }
}

static void assert_vmath_complex_float_binary_close(float _Complex actual, float _Complex expected, float tol) {
    assert_vmath_complex_float_binary_component(crealf(actual), crealf(expected), tol);
    assert_vmath_complex_float_binary_component(cimagf(actual), cimagf(expected), tol);
}

static void test_vmath_complex_float_binary_zero_length(void) {
    TEST_CASE(VMATH_COMPLEX_FLOAT_BINARY_LABEL " zero-length no-op");

    const float _Complex a[1] = {csetf(1.5f, 0.5f)};
    const float _Complex b[1] = {csetf(2.0f, -0.25f)};
    float _Complex y[1] = {csetf(321.0f, -123.0f)};

    VMATH_COMPLEX_FLOAT_BINARY_CALL(0, a, b, y);

    ASSERT_EQ_FLT(crealf(y[0]), 321.0f, 0.0f, VMATH_COMPLEX_FLOAT_BINARY_LABEL " zero-length real");
    ASSERT_EQ_FLT(cimagf(y[0]), -123.0f, 0.0f, VMATH_COMPLEX_FLOAT_BINARY_LABEL " zero-length imag");
}

static void test_vmath_complex_float_binary_numeric(void) {
    TEST_CASE(VMATH_COMPLEX_FLOAT_BINARY_LABEL " numeric values");

    const float _Complex a[3] = {VMATH_COMPLEX_FLOAT_BINARY_INPUT_A};
    const float _Complex b[3] = {VMATH_COMPLEX_FLOAT_BINARY_INPUT_B};
    float _Complex y[3] = {0.0f, 0.0f, 0.0f};

    VMATH_COMPLEX_FLOAT_BINARY_CALL(3, a, b, y);

    for (int index = 0; index < 3; index++) {
        const float _Complex expected = VMATH_COMPLEX_FLOAT_BINARY_REF(a[index], b[index]);
        assert_vmath_complex_float_binary_close(y[index], expected, VMATH_COMPLEX_FLOAT_BINARY_TOL);
    }
}

static void test_vmath_complex_float_binary_special_values(void) {
    TEST_CASE(VMATH_COMPLEX_FLOAT_BINARY_LABEL " special values");

    const float _Complex a[3] = {csetf(NAN, 0.0f), csetf(INFINITY, 1.0f), csetf(-0.0f, -0.0f)};
    const float _Complex b[3] = {csetf(1.0f, 0.0f), csetf(2.0f, 0.0f), csetf(3.0f, 0.0f)};
    float _Complex y[3] = {0.0f, 0.0f, 0.0f};

    VMATH_COMPLEX_FLOAT_BINARY_CALL(3, a, b, y);

    for (int index = 0; index < 3; index++) {
        const float _Complex expected = VMATH_COMPLEX_FLOAT_BINARY_REF(a[index], b[index]);
        assert_vmath_complex_float_binary_close(y[index], expected, VMATH_COMPLEX_FLOAT_BINARY_TOL);
    }
}

int main(void) {
    TEST_SUITE(VMATH_COMPLEX_FLOAT_BINARY_LABEL "_basic");
    test_vmath_complex_float_binary_zero_length();
    test_vmath_complex_float_binary_numeric();
    test_vmath_complex_float_binary_special_values();
    print_test_summary(VMATH_COMPLEX_FLOAT_BINARY_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif