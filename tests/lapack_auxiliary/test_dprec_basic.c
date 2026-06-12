/* Test for dprec_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dprec_(double *anorm, double *bnorm, double *xnorm, double *prec);

static void test_dprec_basic(void) {
    TEST_SUITE("dprec_ basic");

    TEST_CASE("computes the current refinement precision formula");
    {
        double anorm = 4.0;
        double bnorm = 2.0;
        double xnorm = 3.0;
        double prec = 0.0;
        double expected = 2.220446049250313e-16 * (((anorm * xnorm) + bnorm) / bnorm);

        dprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, expected, 1.0e-12, "formula result");
    }

    TEST_CASE("returns machine epsilon when anorm or xnorm is zero");
    {
        double anorm = 0.0;
        double bnorm = 5.0;
        double xnorm = 7.0;
        double prec = 0.0;

        dprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, 2.220446049250313e-16, 0.0, "zero anorm epsilon");

        anorm = 5.0;
        xnorm = 0.0;
        prec = 0.0;
        dprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, 2.220446049250313e-16, 0.0, "zero xnorm epsilon");
    }

    TEST_CASE("falls back to machine epsilon when bnorm is non-positive");
    {
        double anorm = 4.0;
        double bnorm = 0.0;
        double xnorm = 3.0;
        double prec = 0.0;

        dprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_DBL(prec, 2.220446049250313e-16, 0.0, "zero bnorm epsilon");
    }
}

int main(void) {
    srand(42);
    test_dprec_basic();
    print_test_summary("dprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
