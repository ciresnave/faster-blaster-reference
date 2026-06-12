/* Test for sprec_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sprec_(float *anorm, float *bnorm, float *xnorm, float *prec);

static void test_sprec_basic(void) {
    TEST_SUITE("sprec_ basic");

    TEST_CASE("computes the current refinement precision formula");
    {
        float anorm = 4.0F;
        float bnorm = 2.0F;
        float xnorm = 3.0F;
        float prec = 0.0F;
        float expected = 1.1920929e-07F * (((anorm * xnorm) + bnorm) / bnorm);

        sprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, expected, 1.0e-6F, "formula result");
    }

    TEST_CASE("returns machine epsilon when anorm or xnorm is zero");
    {
        float anorm = 0.0F;
        float bnorm = 5.0F;
        float xnorm = 7.0F;
        float prec = 0.0F;

        sprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, 1.1920929e-07F, 0.0F, "zero anorm epsilon");

        anorm = 5.0F;
        xnorm = 0.0F;
        prec = 0.0F;
        sprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, 1.1920929e-07F, 0.0F, "zero xnorm epsilon");
    }

    TEST_CASE("falls back to machine epsilon when bnorm is non-positive");
    {
        float anorm = 4.0F;
        float bnorm = 0.0F;
        float xnorm = 3.0F;
        float prec = 0.0F;

        sprec_(&anorm, &bnorm, &xnorm, &prec);
        ASSERT_EQ_FLT(prec, 1.1920929e-07F, 0.0F, "zero bnorm epsilon");
    }
}

int main(void) {
    srand(42);
    test_sprec_basic();
    print_test_summary("sprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
