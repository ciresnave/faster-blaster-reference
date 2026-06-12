/* Individual test for dnrm2_ (double float Euclidean norm) */
#include "../test_common.h"
#include <stdio.h>

extern double dnrm2_(int *n, const double *dx, int *incx);

static void test_dnrm2_basic(void) {
    TEST_SUITE("dnrm2_ basic");

    {
        TEST_CASE("norm([3,4,0]) = 5.0");
        int n = 3, incx = 1;
        double dx[3] = {3.0, 4.0, 0.0};
        double result = dnrm2_(&n, dx, &incx);
        ASSERT_EQ_DBL(result, 5.0, 1e-12, "dnrm2([3,4,0]) == 5");
    }

    {
        TEST_CASE("norm([0,0]) = 0.0");
        int n = 2, incx = 1;
        double dx[2] = {0.0, 0.0};
        double result = dnrm2_(&n, dx, &incx);
        ASSERT_EQ_DBL(result, 0.0, 1e-12, "dnrm2([0,0]) == 0");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        double dx[1] = {NAN};
        double result = dnrm2_(&n, dx, &incx);

        ASSERT_EQ_DBL(result, 0.0, 1e-12, "dnrm2 zero length == 0");
    }

    {
        TEST_CASE("honors non-unit stride");
        int n = 2;
        int incx = 2;
        double dx[3] = {3.0, 99.0, 4.0};
        double result = dnrm2_(&n, dx, &incx);

        ASSERT_EQ_DBL(result, 5.0, 1e-12, "dnrm2 non-unit stride == 5");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        double dx[2] = {3.0, 4.0};
        double result = dnrm2_(&n, dx, &incx);

        ASSERT_EQ_DBL(result, 0.0, 1e-12, "dnrm2 invalid stride == 0");
    }

    {
        TEST_CASE("offset subset norm uses only embedded window");
        int n = 2;
        int incx = 2;
        double dx[5] = {99.0, 2.0, 77.0, 3.0, 55.0};
        double result = dnrm2_(&n, &dx[1], &incx);

        ASSERT_EQ_DBL(result, 3.605551275463989, 1e-12, "dnrm2 offset subset == sqrt(13)");
    }
}

int main(void) {
    srand(42);
    test_dnrm2_basic();
    print_test_summary("dnrm2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
