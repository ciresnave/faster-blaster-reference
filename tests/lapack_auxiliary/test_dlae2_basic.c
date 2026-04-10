/* Tests for dlae2_ */
#include "../test_common.h"

extern void dlae2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void test_dlae2_diagonal_case(void) {
    TEST_SUITE("dlae2_ diagonal case");
    TEST_CASE("Returns the diagonal entries in descending order when b=0");
    {
        double a = 5.0;
        double b = 0.0;
        double c = 2.0;
        double rt1 = 0.0;
        double rt2 = 0.0;

        dlae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_DBL(rt1, 5.0, 1.0e-15, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, 2.0, 1.0e-15, "smallest eigenvalue");
    }
}

static void test_dlae2_coupled_case(void) {
    TEST_SUITE("dlae2_ coupled case");
    TEST_CASE("Computes eigenvalues of [[1,2],[2,3]]");
    {
        double a = 1.0;
        double b = 2.0;
        double c = 3.0;
        double rt1 = 0.0;
        double rt2 = 0.0;

        dlae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_DBL(rt1, 4.2360679774997898, 1.0e-15, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, -0.2360679774997897, 1.0e-15, "smallest eigenvalue");
    }
}

static void test_dlae2_repeated_eigenvalue(void) {
    TEST_SUITE("dlae2_ repeated eigenvalue");
    TEST_CASE("Returns equal eigenvalues for a scalar matrix");
    {
        double a = 2.0;
        double b = 0.0;
        double c = 2.0;
        double rt1 = 0.0;
        double rt2 = 0.0;

        dlae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_DBL(rt1, 2.0, 1.0e-15, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, 2.0, 1.0e-15, "smallest eigenvalue");
    }
}

static void test_dlae2_large_scaling_case(void) {
    TEST_SUITE("dlae2_ scaling");
    TEST_CASE("Handles large equal entries without overflow");
    {
        double a = 1.0e200;
        double b = 1.0e200;
        double c = 1.0e200;
        double rt1 = 0.0;
        double rt2 = 0.0;

        dlae2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_DBL(rt1, 2.0e200, 1.0e-12, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, 0.0, 1.0e-12, "smallest eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_dlae2_diagonal_case();
    test_dlae2_coupled_case();
    test_dlae2_repeated_eigenvalue();
    test_dlae2_large_scaling_case();
    print_test_summary("dlae2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
