/* Tests for dlapy3_ */
#include "../test_common.h"

extern double dlapy3_(double *x, double *y, double *z);

static void test_dlapy3_regular_case(void) {
    TEST_SUITE("dlapy3_ regular case");
    TEST_CASE("Returns 3 for (1, 2, 2)");
    {
        double x = 1.0;
        double y = 2.0;
        double z = 2.0;
        ASSERT_EQ_DBL(dlapy3_(&x, &y, &z), 3.0, 1.0e-15, "3D hypotenuse");
    }
}

static void test_dlapy3_zero_case(void) {
    TEST_SUITE("dlapy3_ zero case");
    TEST_CASE("Returns zero when all inputs are zero");
    {
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        ASSERT_EQ_DBL(dlapy3_(&x, &y, &z), 0.0, 0.0, "all zeros");
    }
}

static void test_dlapy3_permutation_invariance(void) {
    TEST_SUITE("dlapy3_ permutation invariance");
    TEST_CASE("Is invariant to argument order");
    {
        double x = -2.5;
        double y = 9.0;
        double z = 4.0;
        double lhs = dlapy3_(&x, &y, &z);
        double rhs = dlapy3_(&z, &x, &y);
        ASSERT_EQ_DBL(lhs, rhs, 1.0e-15, "same result after permutation");
    }
}

static void test_dlapy3_large_values(void) {
    TEST_SUITE("dlapy3_ scaling");
    TEST_CASE("Avoids overflow for large equal inputs");
    {
        double x = 1.0e200;
        double y = 1.0e200;
        double z = 1.0e200;
        double expected = 1.7320508075688772e200;
        ASSERT_EQ_DBL(dlapy3_(&x, &y, &z), expected, 1.0e-12, "scaled result");
    }
}

static void test_dlapy3_nan_and_infinity_behavior(void) {
    TEST_SUITE("dlapy3_ special values");
    TEST_CASE("Propagates NaN and preserves infinity");
    {
        double nan_value = NAN;
        double finite = 2.0;
        double zero = 0.0;
        double inf_value = INFINITY;

        ASSERT_TRUE(isnan(dlapy3_(&zero, &nan_value, &zero)), "nan propagation");
        ASSERT_TRUE(isinf(dlapy3_(&inf_value, &finite, &zero)), "infinity preservation");
    }
}

int main(void) {
    srand(42);
    test_dlapy3_regular_case();
    test_dlapy3_zero_case();
    test_dlapy3_permutation_invariance();
    test_dlapy3_large_values();
    test_dlapy3_nan_and_infinity_behavior();
    print_test_summary("dlapy3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
