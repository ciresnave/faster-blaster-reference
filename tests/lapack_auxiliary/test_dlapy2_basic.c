/* Tests for dlapy2_ */
#include "../test_common.h"

extern double dlapy2_(double *x, double *y);

static void test_dlapy2_regular_case(void) {
    TEST_SUITE("dlapy2_ regular case");
    TEST_CASE("Returns 5 for the 3-4-5 triangle");
    {
        double x = 3.0;
        double y = 4.0;
        ASSERT_EQ_DBL(dlapy2_(&x, &y), 5.0, 1.0e-15, "hypotenuse");
    }
}

static void test_dlapy2_zero_argument(void) {
    TEST_SUITE("dlapy2_ zero argument");
    TEST_CASE("Returns the absolute value when one argument is zero");
    {
        double x = -7.5;
        double y = 0.0;
        ASSERT_EQ_DBL(dlapy2_(&x, &y), 7.5, 1.0e-15, "absolute value");
    }
}

static void test_dlapy2_symmetry(void) {
    TEST_SUITE("dlapy2_ symmetry");
    TEST_CASE("Is symmetric in its arguments");
    {
        double x = -2.5;
        double y = 9.0;
        double lhs = dlapy2_(&x, &y);
        double rhs = dlapy2_(&y, &x);
        ASSERT_EQ_DBL(lhs, rhs, 1.0e-15, "symmetric result");
    }
}

static void test_dlapy2_large_values(void) {
    TEST_SUITE("dlapy2_ scaling");
    TEST_CASE("Avoids overflow for large equal inputs");
    {
        double x = 1.0e200;
        double y = 1.0e200;
        double expected = 1.4142135623730951e200;
        ASSERT_EQ_DBL(dlapy2_(&x, &y), expected, 1.0e-12, "scaled result");
    }
}

static void test_dlapy2_nan_and_infinity_behavior(void) {
    TEST_SUITE("dlapy2_ special values");
    TEST_CASE("Propagates NaN and preserves infinity");
    {
        double nan_value = NAN;
        double finite = 2.0;
        double inf_value = INFINITY;

        ASSERT_TRUE(isnan(dlapy2_(&nan_value, &finite)), "nan propagation");
        ASSERT_TRUE(isinf(dlapy2_(&inf_value, &finite)), "infinity preservation");
    }
}

int main(void) {
    srand(42);
    test_dlapy2_regular_case();
    test_dlapy2_zero_argument();
    test_dlapy2_symmetry();
    test_dlapy2_large_values();
    test_dlapy2_nan_and_infinity_behavior();
    print_test_summary("dlapy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
