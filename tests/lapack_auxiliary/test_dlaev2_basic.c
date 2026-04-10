/* Tests for dlaev2_ */
#include "../test_common.h"

extern void dlaev2_(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1);

static double offdiag_residual_d(double a, double b, double c, double cs, double sn) {
    return (b * ((cs * cs) - (sn * sn))) - (cs * sn * (a - c));
}

static void test_dlaev2_diagonal_case(void) {
    TEST_SUITE("dlaev2_ diagonal case");
    TEST_CASE("Returns sorted eigenvalues and identity rotation for diagonal input");
    {
        double a = 5.0;
        double b = 0.0;
        double c = 2.0;
        double rt1 = 0.0;
        double rt2 = 0.0;
        double cs1 = 0.0;
        double sn1 = 0.0;

        dlaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);

        ASSERT_EQ_DBL(rt1, 5.0, 1.0e-15, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, 2.0, 1.0e-15, "smallest eigenvalue");
        ASSERT_EQ_DBL(cs1, 1.0, 1.0e-15, "cs1");
        ASSERT_EQ_DBL(sn1, 0.0, 1.0e-15, "sn1");
    }
}

static void test_dlaev2_coupled_case(void) {
    TEST_SUITE("dlaev2_ coupled case");
    TEST_CASE("Produces normalized rotation and correct eigenvalues for [[1,2],[2,3]]");
    {
        double a = 1.0;
        double b = 2.0;
        double c = 3.0;
        double rt1 = 0.0;
        double rt2 = 0.0;
        double cs1 = 0.0;
        double sn1 = 0.0;
        double norm_sq;
        double residual;

        dlaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);

        norm_sq = (cs1 * cs1) + (sn1 * sn1);
        residual = offdiag_residual_d(a, b, c, cs1, sn1);

        ASSERT_EQ_DBL(rt1, 4.2360679774997898, 1.0e-15, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, -0.2360679774997897, 1.0e-15, "smallest eigenvalue");
        ASSERT_EQ_DBL(norm_sq, 1.0, 1.0e-12, "rotation normalized");
        ASSERT_EQ_DBL(residual, 0.0, 1.0e-12, "off-diagonal eliminated");
    }
}

static void test_dlaev2_large_scaling_case(void) {
    TEST_SUITE("dlaev2_ scaling");
    TEST_CASE("Handles large equal entries without overflow");
    {
        double a = 1.0e200;
        double b = 1.0e200;
        double c = 1.0e200;
        double rt1 = 0.0;
        double rt2 = 0.0;
        double cs1 = 0.0;
        double sn1 = 0.0;
        double residual;

        dlaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);
        residual = offdiag_residual_d(a, b, c, cs1, sn1);

        ASSERT_EQ_DBL(rt1, 2.0e200, 1.0e-12, "largest eigenvalue");
        ASSERT_EQ_DBL(rt2, 0.0, 1.0e-12, "smallest eigenvalue");
        ASSERT_EQ_DBL(residual, 0.0, 1.0e-12, "off-diagonal eliminated");
    }
}

int main(void) {
    srand(42);
    test_dlaev2_diagonal_case();
    test_dlaev2_coupled_case();
    test_dlaev2_large_scaling_case();
    print_test_summary("dlaev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
