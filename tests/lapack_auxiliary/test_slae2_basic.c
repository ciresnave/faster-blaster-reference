/* Tests for slae2_ */
#include "../test_common.h"

extern void slae2_(const float *a, const float *b, const float *c, float *rt1, float *rt2);

static void test_slae2_diagonal_case(void) {
    TEST_SUITE("slae2_ diagonal case");
    TEST_CASE("Returns the diagonal entries in descending order when b=0");
    {
        float a = 5.0F;
        float b = 0.0F;
        float c = 2.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;

        slae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_FLT(rt1, 5.0F, 1.0e-6F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, 2.0F, 1.0e-6F, "smallest eigenvalue");
    }
}

static void test_slae2_coupled_case(void) {
    TEST_SUITE("slae2_ coupled case");
    TEST_CASE("Computes eigenvalues of [[1,2],[2,3]]");
    {
        float a = 1.0F;
        float b = 2.0F;
        float c = 3.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;

        slae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_FLT(rt1, 4.2360678F, 1.0e-5F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, -0.23606798F, 1.0e-5F, "smallest eigenvalue");
    }
}

static void test_slae2_repeated_eigenvalue(void) {
    TEST_SUITE("slae2_ repeated eigenvalue");
    TEST_CASE("Returns equal eigenvalues for a scalar matrix");
    {
        float a = 2.0F;
        float b = 0.0F;
        float c = 2.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;

        slae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_FLT(rt1, 2.0F, 1.0e-6F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, 2.0F, 1.0e-6F, "smallest eigenvalue");
    }
}

static void test_slae2_large_scaling_case(void) {
    TEST_SUITE("slae2_ scaling");
    TEST_CASE("Handles large equal entries without overflow");
    {
        float a = 1.0e20F;
        float b = 1.0e20F;
        float c = 1.0e20F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;

        slae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_FLT(rt1, 2.0e20F, 1.0e-5F, "largest eigenvalue");
        ASSERT_EQ_FLT(rt2, 0.0F, 1.0e-5F, "smallest eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_slae2_diagonal_case();
    test_slae2_coupled_case();
    test_slae2_repeated_eigenvalue();
    test_slae2_large_scaling_case();
    print_test_summary("slae2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
