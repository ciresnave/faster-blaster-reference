/* Test for zprec_ */
#include "../test_common.h"
#include <float.h>
#include <stdlib.h>

extern void zprec_(const double *anorm, const double *bnorm, const double *xnorm, double *prec);

static void test_zprec_basic(void) {
    TEST_SUITE("zprec_ basic");

    TEST_CASE("computes the current refinement precision formula");
    {
        double anorm = 4.0;
        double bnorm = 2.0;
        double xnorm = 3.0;
        double prec = 0.0;
        double expected = DBL_EPSILON * (((anorm * xnorm) + bnorm) / bnorm);

        zprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, expected, 0.0, "formula result");
    }

    TEST_CASE("returns machine epsilon when anorm or xnorm is zero");
    {
        double anorm = 0.0;
        double bnorm = 5.0;
        double xnorm = 7.0;
        double prec = 0.0;

        zprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, DBL_EPSILON, 0.0, "zero anorm epsilon");

        anorm = 5.0;
        xnorm = 0.0;
        prec = 0.0;
        zprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, DBL_EPSILON, 0.0, "zero xnorm epsilon");
    }

    TEST_CASE("falls back to machine epsilon when bnorm is non-positive");
    {
        double anorm = 4.0;
        double bnorm = 0.0;
        double xnorm = 3.0;
        double prec = 0.0;

        zprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, DBL_EPSILON, 0.0, "zero bnorm epsilon");
    }
}

int main(void) {
    srand(42);
    test_zprec_basic();
    print_test_summary("zprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
