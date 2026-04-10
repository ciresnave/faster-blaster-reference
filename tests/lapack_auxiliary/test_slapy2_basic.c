/* Tests for slapy2_ */
#include "../test_common.h"

extern float slapy2_(float *x, float *y);

static void test_slapy2_regular_case(void) {
    TEST_SUITE("slapy2_ regular case");
    TEST_CASE("Returns 5 for the 3-4-5 triangle");
    {
        float x = 3.0F;
        float y = 4.0F;
        ASSERT_EQ_FLT(slapy2_(&x, &y), 5.0F, 1.0e-6F, "hypotenuse");
    }
}

static void test_slapy2_zero_argument(void) {
    TEST_SUITE("slapy2_ zero argument");
    TEST_CASE("Returns the absolute value when one argument is zero");
    {
        float x = -7.5F;
        float y = 0.0F;
        ASSERT_EQ_FLT(slapy2_(&x, &y), 7.5F, 1.0e-6F, "absolute value");
    }
}

static void test_slapy2_symmetry(void) {
    TEST_SUITE("slapy2_ symmetry");
    TEST_CASE("Is symmetric in its arguments");
    {
        float x = -2.5F;
        float y = 9.0F;
        float lhs = slapy2_(&x, &y);
        float rhs = slapy2_(&y, &x);
        ASSERT_EQ_FLT(lhs, rhs, 1.0e-6F, "symmetric result");
    }
}

static void test_slapy2_large_values(void) {
    TEST_SUITE("slapy2_ scaling");
    TEST_CASE("Avoids overflow for large equal inputs");
    {
        float x = 1.0e20F;
        float y = 1.0e20F;
        float expected = 1.41421356e20F;
        ASSERT_EQ_FLT(slapy2_(&x, &y), expected, 1.0e-5F, "scaled result");
    }
}

static void test_slapy2_nan_and_infinity_behavior(void) {
    TEST_SUITE("slapy2_ special values");
    TEST_CASE("Propagates NaN and preserves infinity");
    {
        float nan_value = NAN;
        float finite = 2.0F;
        float inf_value = INFINITY;

        ASSERT_TRUE(isnan(slapy2_(&nan_value, &finite)), "nan propagation");
        ASSERT_TRUE(isinf(slapy2_(&inf_value, &finite)), "infinity preservation");
    }
}

int main(void) {
    srand(42);
    test_slapy2_regular_case();
    test_slapy2_zero_argument();
    test_slapy2_symmetry();
    test_slapy2_large_values();
    test_slapy2_nan_and_infinity_behavior();
    print_test_summary("slapy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
