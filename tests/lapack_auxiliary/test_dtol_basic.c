/* Tests for dtol_ */
#include "../test_common.h"

extern void dtol_(double *a, double *eps, double *tol);

static void test_dtol_basic(void) {
    TEST_SUITE("dtol_ basic");

    TEST_CASE("Zero magnitude falls back to epsilon");
    {
        double a = 0.0;
        double eps = 1.0e-12;
        double tol = 0.0;

        dtol_(&a, &eps, &tol);

        ASSERT_EQ_DBL(tol, 1.0e-12, 1.0e-15, "dtol_ zero fallback");
    }

    TEST_CASE("Large magnitude scales tolerance");
    {
        double a = -12.0;
        double eps = 2.0e-8;
        double tol = 0.0;

        dtol_(&a, &eps, &tol);

        ASSERT_EQ_DBL(tol, 2.4e-7, 1.0e-15, "dtol_ scaled tolerance");
    }

    TEST_CASE("Negative epsilon is treated by magnitude");
    {
        double a = 3.0;
        double eps = -5.0e-10;
        double tol = 0.0;

        dtol_(&a, &eps, &tol);

        ASSERT_EQ_DBL(tol, 1.5e-9, 1.0e-18, "dtol_ absolute epsilon");
    }

    TEST_CASE("null inputs leave the output sentinel unchanged");
    {
        double a = 2.0;
        double eps = 1.0e-3;
        double tol = 9.0;

        dtol_(NULL, &eps, &tol);
        ASSERT_EQ_DBL(tol, 9.0, 0.0, "dtol_ null a leaves tol unchanged");

        dtol_(&a, NULL, &tol);
        ASSERT_EQ_DBL(tol, 9.0, 0.0, "dtol_ null eps leaves tol unchanged");
    }
}

int main(void) {
    srand(42);
    test_dtol_basic();
    print_test_summary("dtol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
