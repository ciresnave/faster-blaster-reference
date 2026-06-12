/* Tests for ctol_ */
#include "../test_common.h"

extern void ctol_(float *a_re, float *a_im, float *eps, float *tol);

static void test_ctol_basic(void) {
    TEST_SUITE("ctol_ basic");

    TEST_CASE("Zero magnitude falls back to epsilon");
    {
        float a_re = 0.0F;
        float a_im = 0.0F;
        float eps = 1.0e-5F;
        float tol = 0.0F;

        ctol_(&a_re, &a_im, &eps, &tol);

        ASSERT_EQ_FLT(tol, 1.0e-5F, 1.0e-8F, "ctol_ zero fallback");
    }

    TEST_CASE("Complex magnitude scales tolerance");
    {
        float a_re = 3.0F;
        float a_im = 4.0F;
        float eps = 1.0e-4F;
        float tol = 0.0F;

        ctol_(&a_re, &a_im, &eps, &tol);

        ASSERT_EQ_FLT(tol, 5.0e-4F, 1.0e-7F, "ctol_ scaled tolerance");
    }

    TEST_CASE("Negative epsilon is treated by magnitude");
    {
        float a_re = 1.0F;
        float a_im = 0.0F;
        float eps = -2.0e-4F;
        float tol = 0.0F;

        ctol_(&a_re, &a_im, &eps, &tol);

        ASSERT_EQ_FLT(tol, 2.0e-4F, 1.0e-7F, "ctol_ absolute epsilon");
    }

    TEST_CASE("null inputs leave the output sentinel unchanged");
    {
        float a_re = 1.0F;
        float a_im = -2.0F;
        float eps = 1.0e-3F;
        float tol = 9.0F;

        ctol_(NULL, &a_im, &eps, &tol);
        ASSERT_EQ_FLT(tol, 9.0F, 0.0F, "ctol_ null real part leaves tol unchanged");

        ctol_(&a_re, NULL, &eps, &tol);
        ASSERT_EQ_FLT(tol, 9.0F, 0.0F, "ctol_ null imag part leaves tol unchanged");

        ctol_(&a_re, &a_im, NULL, &tol);
        ASSERT_EQ_FLT(tol, 9.0F, 0.0F, "ctol_ null eps leaves tol unchanged");
    }
}

int main(void) {
    srand(42);
    test_ctol_basic();
    print_test_summary("ctol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
