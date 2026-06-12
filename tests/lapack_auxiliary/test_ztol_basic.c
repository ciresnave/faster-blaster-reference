/* Tests for ztol_ */
#include "../test_common.h"

extern void ztol_(double *a_re, double *a_im, double *eps, double *tol);

static void test_ztol_basic(void) {
    TEST_SUITE("ztol_ basic");

    TEST_CASE("Zero magnitude falls back to epsilon");
    {
        double a_re = 0.0;
        double a_im = 0.0;
        double eps = 1.0e-12;
        double tol = 0.0;

        ztol_(&a_re, &a_im, &eps, &tol);

        ASSERT_EQ_DBL(tol, 1.0e-12, 1.0e-15, "ztol_ zero fallback");
    }

    TEST_CASE("Complex magnitude scales tolerance");
    {
        double a_re = 5.0;
        double a_im = 12.0;
        double eps = 1.0e-9;
        double tol = 0.0;

        ztol_(&a_re, &a_im, &eps, &tol);

        ASSERT_EQ_DBL(tol, 1.3e-8, 1.0e-18, "ztol_ scaled tolerance");
    }

    TEST_CASE("Negative epsilon is treated by magnitude");
    {
        double a_re = 1.0;
        double a_im = 0.0;
        double eps = -4.0e-10;
        double tol = 0.0;

        ztol_(&a_re, &a_im, &eps, &tol);

        ASSERT_EQ_DBL(tol, 4.0e-10, 1.0e-18, "ztol_ absolute epsilon");
    }

    TEST_CASE("null inputs leave the output sentinel unchanged");
    {
        double a_re = 1.0;
        double a_im = -2.0;
        double eps = 1.0e-6;
        double tol = 9.0;

        ztol_(NULL, &a_im, &eps, &tol);
        ASSERT_EQ_DBL(tol, 9.0, 0.0, "ztol_ null real part leaves tol unchanged");

        ztol_(&a_re, NULL, &eps, &tol);
        ASSERT_EQ_DBL(tol, 9.0, 0.0, "ztol_ null imag part leaves tol unchanged");

        ztol_(&a_re, &a_im, NULL, &tol);
        ASSERT_EQ_DBL(tol, 9.0, 0.0, "ztol_ null eps leaves tol unchanged");
    }
}

int main(void) {
    srand(42);
    test_ztol_basic();
    print_test_summary("ztol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
