/* Test for dlaesy_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaesy_(double *a, double *b, double *c, double *rt1, double *rt2, double *evscal, double *cs1, double *sn1);

static void test_dlaesy_basic(void) {
    TEST_SUITE("dlaesy_ basic");

    TEST_CASE("diagonal matrix returns eigenvalues sorted by magnitude");
    {
        double a = 1.0;
        double b = 0.0;
        double c = 3.0;
        double rt1 = 0.0;
        double rt2 = 0.0;
        double evscal = -7.0;
        double cs1 = 0.0;
        double sn1 = 0.0;

        dlaesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        ASSERT_EQ_DBL(rt1, 3.0, 1.0e-12, "rt1");
        ASSERT_EQ_DBL(rt2, 1.0, 1.0e-12, "rt2");
        ASSERT_EQ_DBL(cs1, 0.0, 1.0e-12, "cs1");
        ASSERT_EQ_DBL(sn1, 1.0, 1.0e-12, "sn1");
        ASSERT_EQ_DBL(evscal, 1.0, 1.0e-12, "evscal");
    }

    TEST_CASE("off-diagonal symmetric matrix satisfies eigen identities");
    {
        double a = 1.0;
        double b = 2.0;
        double c = 3.0;
        double rt1 = 0.0;
        double rt2 = 0.0;
        double evscal = 0.0;
        double cs1 = 0.0;
        double sn1 = 0.0;
        double trace;
        double determinant;
        double residual0;
        double residual1;
        double norm;

        dlaesy_(&a, &b, &c, &rt1, &rt2, &evscal, &cs1, &sn1);

        trace = rt1 + rt2;
        determinant = rt1 * rt2;
        residual0 = (a * cs1) + (b * sn1) - (rt1 * cs1);
        residual1 = (b * cs1) + (c * sn1) - (rt1 * sn1);
        norm = (cs1 * cs1) + (sn1 * sn1);

        ASSERT_TRUE(fabs(rt1) >= fabs(rt2), "rt1 has greater magnitude");
        ASSERT_EQ_DBL(trace, 4.0, 1.0e-12, "trace");
        ASSERT_EQ_DBL(determinant, -1.0, 1.0e-12, "determinant");
        ASSERT_EQ_DBL(residual0, 0.0, 1.0e-12, "eigenvector residual row 0");
        ASSERT_EQ_DBL(residual1, 0.0, 1.0e-12, "eigenvector residual row 1");
        ASSERT_EQ_DBL(norm, 1.0, 1.0e-12, "normalized eigenvector");
        ASSERT_EQ_DBL(evscal, cs1, 1.0e-12, "evscal matches cs1");
    }
}

int main(void) {
    srand(42);
    test_dlaesy_basic();
    print_test_summary("dlaesy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
