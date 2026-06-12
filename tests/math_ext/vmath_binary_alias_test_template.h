#include <math.h>

#include "fb_math.h"
#include "test_common.h"

#if defined(VMATH_BINARY_ALIAS_LABEL) && defined(VMATH_BINARY_ALIAS_CALL) && defined(VMATH_BINARY_TYPED_CALL) &&       \
    defined(VMATH_BINARY_INPUT_A) && defined(VMATH_BINARY_INPUT_B) && defined(VMATH_BINARY_TOL)

static void test_vmath_binary_alias_zero_length(void) {
    TEST_CASE(VMATH_BINARY_ALIAS_LABEL " zero-length no-op");

    const float a[1] = {1.5f};
    const float b[1] = {2.0f};
    float y_alias[1] = {321.0f};
    float y_typed[1] = {321.0f};

    VMATH_BINARY_ALIAS_CALL(0, a, b, y_alias);
    VMATH_BINARY_TYPED_CALL(0, a, b, y_typed);

    ASSERT_EQ_FLT(y_alias[0], 321.0f, 0.0f, VMATH_BINARY_ALIAS_LABEL " alias zero-length result");
    ASSERT_EQ_FLT(y_typed[0], 321.0f, 0.0f, VMATH_BINARY_ALIAS_LABEL " typed zero-length result");
}

static void test_vmath_binary_alias_numeric(void) {
    TEST_CASE(VMATH_BINARY_ALIAS_LABEL " matches typed implementation");

    const float a[3] = {VMATH_BINARY_INPUT_A};
    const float b[3] = {VMATH_BINARY_INPUT_B};
    float y_alias[3] = {0.0f, 0.0f, 0.0f};
    float y_typed[3] = {0.0f, 0.0f, 0.0f};

    VMATH_BINARY_ALIAS_CALL(3, a, b, y_alias);
    VMATH_BINARY_TYPED_CALL(3, a, b, y_typed);

    for (int index = 0; index < 3; index++) {
        ASSERT_EQ_FLT(y_alias[index], y_typed[index], VMATH_BINARY_TOL,
                      VMATH_BINARY_ALIAS_LABEL " element matches typed result");
    }
}

static void test_vmath_binary_alias_special_values(void) {
    TEST_CASE(VMATH_BINARY_ALIAS_LABEL " special values");

    const float a[3] = {NAN, INFINITY, -0.0f};
    const float b[3] = {1.0f, 2.0f, 3.0f};
    float y_alias[3] = {0.0f, 0.0f, 0.0f};
    float y_typed[3] = {0.0f, 0.0f, 0.0f};

    VMATH_BINARY_ALIAS_CALL(3, a, b, y_alias);
    VMATH_BINARY_TYPED_CALL(3, a, b, y_typed);

    for (int index = 0; index < 3; index++) {
        if (isnan(y_typed[index])) {
            ASSERT_TRUE(isnan(y_alias[index]), VMATH_BINARY_ALIAS_LABEL " preserves NaN classification");
        } else if (isinf(y_typed[index])) {
            ASSERT_TRUE(isinf(y_alias[index]), VMATH_BINARY_ALIAS_LABEL " preserves infinity classification");
            ASSERT_EQ_INT(signbit(y_alias[index]) ? 1 : 0, signbit(y_typed[index]) ? 1 : 0,
                          VMATH_BINARY_ALIAS_LABEL " preserves infinity sign");
        } else {
            ASSERT_EQ_FLT(y_alias[index], y_typed[index], VMATH_BINARY_TOL,
                          VMATH_BINARY_ALIAS_LABEL " preserves finite special-case result");
        }
    }
}

int main(void) {
    TEST_SUITE(VMATH_BINARY_ALIAS_LABEL "_basic");
    test_vmath_binary_alias_zero_length();
    test_vmath_binary_alias_numeric();
    test_vmath_binary_alias_special_values();
    print_test_summary(VMATH_BINARY_ALIAS_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#endif