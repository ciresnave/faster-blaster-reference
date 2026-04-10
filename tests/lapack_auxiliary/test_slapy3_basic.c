/* Tests for slapy3_ */
#include "../test_common.h"

extern float slapy3_(float *x, float *y, float *z);

static void test_slapy3_regular_case(void) {
    TEST_SUITE("slapy3_ regular case");
    TEST_CASE("Returns 3 for (1, 2, 2)");
    {
        float x = 1.0F;
        float y = 2.0F;
        float z = 2.0F;
        ASSERT_EQ_FLT(slapy3_(&x, &y, &z), 3.0F, 1.0e-6F, "3D hypotenuse");
    }
}

static void test_slapy3_zero_case(void) {
    TEST_SUITE("slapy3_ zero case");
    TEST_CASE("Returns the sum of magnitudes when all inputs are zero");
    {
        float x = 0.0F;
        float y = 0.0F;
        float z = 0.0F;
        ASSERT_EQ_FLT(slapy3_(&x, &y, &z), 0.0F, 0.0F, "all zeros");
    }
}

static void test_slapy3_permutation_invariance(void) {
    TEST_SUITE("slapy3_ permutation invariance");
    TEST_CASE("Is invariant to argument order");
    {
        float x = -2.5F;
        float y = 9.0F;
        float z = 4.0F;
        float lhs = slapy3_(&x, &y, &z);
        float rhs = slapy3_(&z, &x, &y);
        ASSERT_EQ_FLT(lhs, rhs, 1.0e-6F, "same result after permutation");
    }
}

static void test_slapy3_large_values(void) {
    TEST_SUITE("slapy3_ scaling");
    TEST_CASE("Avoids overflow for large equal inputs");
    {
        float x = 1.0e20F;
        float y = 1.0e20F;
        float z = 1.0e20F;
        float expected = 1.7320508e20F;
        ASSERT_EQ_FLT(slapy3_(&x, &y, &z), expected, 1.0e-5F, "scaled result");
    }
}

static void test_slapy3_nan_and_infinity_behavior(void) {
    TEST_SUITE("slapy3_ special values");
    TEST_CASE("Propagates NaN and preserves infinity");
    {
        float nan_value = NAN;
        float finite = 2.0F;
        float zero = 0.0F;
        float inf_value = INFINITY;

        ASSERT_TRUE(isnan(slapy3_(&zero, &nan_value, &zero)), "nan propagation");
        ASSERT_TRUE(isinf(slapy3_(&inf_value, &finite, &zero)), "infinity preservation");
    }
}

int main(void) {
    srand(42);
    test_slapy3_regular_case();
    test_slapy3_zero_case();
    test_slapy3_permutation_invariance();
    test_slapy3_large_values();
    test_slapy3_nan_and_infinity_behavior();
    print_test_summary("slapy3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
