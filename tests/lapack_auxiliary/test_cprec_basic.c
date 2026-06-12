/* Test for cprec_ */
#include "../test_common.h"
#include <float.h>
#include <stdlib.h>

extern void cprec_(const float *anorm, const float *bnorm, const float *xnorm, float *prec);

static void test_cprec_basic(void) {
    TEST_SUITE("cprec_ basic");

    TEST_CASE("computes the current refinement precision formula");
    {
        float anorm = 4.0F;
        float bnorm = 2.0F;
        float xnorm = 3.0F;
        float prec = 0.0F;
        float expected = FLT_EPSILON * (((anorm * xnorm) + bnorm) / bnorm);

        cprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, expected, 0.0F, "formula result");
    }

    TEST_CASE("returns machine epsilon when anorm or xnorm is zero");
    {
        float anorm = 0.0F;
        float bnorm = 5.0F;
        float xnorm = 7.0F;
        float prec = 0.0F;

        cprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, FLT_EPSILON, 0.0F, "zero anorm epsilon");

        anorm = 5.0F;
        xnorm = 0.0F;
        prec = 0.0F;
        cprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, FLT_EPSILON, 0.0F, "zero xnorm epsilon");
    }

    TEST_CASE("falls back to machine epsilon when bnorm is non-positive");
    {
        float anorm = 4.0F;
        float bnorm = 0.0F;
        float xnorm = 3.0F;
        float prec = 0.0F;

        cprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, FLT_EPSILON, 0.0F, "zero bnorm epsilon");
    }
}

int main(void) {
    srand(42);
    test_cprec_basic();
    print_test_summary("cprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
