#include <math.h>

#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_UNARY_ALIAS_LABEL) && defined(VMATH_UNARY_ALIAS_CALL) && defined(VMATH_UNARY_TYPED_CALL) &&          \
    defined(VMATH_UNARY_INPUTS) && defined(VMATH_UNARY_TOL)

static void test_vmath_unary_alias_zero_length(void) {
    TEST_CASE(VMATH_UNARY_ALIAS_LABEL " zero-length no-op");

    const float x[1] = {0.25f};
    float y_alias[1] = {123.0f};
    float y_typed[1] = {123.0f};

    VMATH_UNARY_ALIAS_CALL(0, x, y_alias);
    VMATH_UNARY_TYPED_CALL(0, x, y_typed);

    ASSERT_EQ_FLT(y_alias[0], 123.0f, 0.0f, VMATH_UNARY_ALIAS_LABEL " alias zero-length result");
    ASSERT_EQ_FLT(y_typed[0], 123.0f, 0.0f, VMATH_UNARY_ALIAS_LABEL " typed zero-length result");
}

static void test_vmath_unary_alias_numeric(void) {
    TEST_CASE(VMATH_UNARY_ALIAS_LABEL " matches typed implementation");

    const float x[3] = {VMATH_UNARY_INPUTS};
    float y_alias[3] = {0.0f, 0.0f, 0.0f};
    float y_typed[3] = {0.0f, 0.0f, 0.0f};

    VMATH_UNARY_ALIAS_CALL(3, x, y_alias);
    VMATH_UNARY_TYPED_CALL(3, x, y_typed);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_FLT(y_alias[index], y_typed[index], VMATH_UNARY_TOL,
                      VMATH_UNARY_ALIAS_LABEL " element matches typed result");
    }
}

static void test_vmath_unary_alias_special_values(void) {
    TEST_CASE(VMATH_UNARY_ALIAS_LABEL " special values");

    const float x[3] = {NAN, INFINITY, -0.0f};
    float y_alias[3] = {0.0f, 0.0f, 0.0f};
    float y_typed[3] = {0.0f, 0.0f, 0.0f};

    VMATH_UNARY_ALIAS_CALL(3, x, y_alias);
    VMATH_UNARY_TYPED_CALL(3, x, y_typed);

    for (int index = 0; index < 3; index++) {
        if (isnan(y_typed[index])) {
            ASSERT_TRUE(isnan(y_alias[index]), VMATH_UNARY_ALIAS_LABEL " preserves NaN classification");
        } else if (isinf(y_typed[index])) {
            ASSERT_TRUE(isinf(y_alias[index]), VMATH_UNARY_ALIAS_LABEL " preserves infinity classification");
            ASSERT_EQ_INT(signbit(y_alias[index]) ? 1 : 0, signbit(y_typed[index]) ? 1 : 0,
                          VMATH_UNARY_ALIAS_LABEL " preserves infinity sign");
        } else {
            ASSERT_EQ_FLT(y_alias[index], y_typed[index], VMATH_UNARY_TOL,
                          VMATH_UNARY_ALIAS_LABEL " preserves finite special-case result");
        }
    }
}

int main(void) {
    TEST_SUITE(VMATH_UNARY_ALIAS_LABEL "_basic");
    test_vmath_unary_alias_zero_length();
    test_vmath_unary_alias_numeric();
    test_vmath_unary_alias_special_values();
    print_test_summary(VMATH_UNARY_ALIAS_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif