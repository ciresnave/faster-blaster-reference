/* Individual test for dznrm2_ (Euclidean norm of double complex vector) */
#include "../test_common.h"
#include <stdio.h>

extern double dznrm2_(int *n, const double _Complex *zx, int *incx);

static void test_dznrm2_basic(void) {
    TEST_SUITE("dznrm2_ basic");

    {
        TEST_CASE("norm([(3+4i)]) = 5.0");
        int n = 1, incx = 1;
        double _Complex zx[1] = {3.0 + 4.0 * _Complex_I};
        double result = dznrm2_(&n, zx, &incx);
        ASSERT_EQ_DBL(result, 5.0, 1e-12, "dznrm2([3+4i]) == 5");
    }

    {
        TEST_CASE("norm([(1+0i),(0+1i)]) = sqrt(2)");
        int n = 2, incx = 1;
        double _Complex zx[2] = {1.0 + 0.0 * _Complex_I, 0.0 + 1.0 * _Complex_I};
        double result = dznrm2_(&n, zx, &incx);
        ASSERT_EQ_DBL(result, 1.4142135623730951, 1e-12, "dznrm2([1+0i,0+1i]) == sqrt(2)");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        double _Complex zx[1] = {NAN - (INFINITY * _Complex_I)};
        double result = dznrm2_(&n, zx, &incx);

        ASSERT_EQ_DBL(result, 0.0, 1e-12, "dznrm2 zero length == 0");
    }

    {
        TEST_CASE("honors non-unit stride");
        int n = 2;
        int incx = 2;
        double _Complex zx[3] = {3.0 + 4.0 * _Complex_I, 20.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double result = dznrm2_(&n, zx, &incx);

        ASSERT_EQ_DBL(result, 5.0, 1e-12, "dznrm2 non-unit stride == 5");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        double _Complex zx[2] = {3.0 + 4.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double result = dznrm2_(&n, zx, &incx);

        ASSERT_EQ_DBL(result, 0.0, 1e-12, "dznrm2 invalid stride == 0");
    }

    {
        TEST_CASE("offset subset norm uses only embedded window");
        int n = 2;
        int incx = 2;
        double _Complex zx[5] = {9.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I, 7.0 + 0.0 * _Complex_I,
                                 0.0 + 3.0 * _Complex_I, 5.0 + 0.0 * _Complex_I};
        double result = dznrm2_(&n, &zx[1], &incx);

        ASSERT_EQ_DBL(result, 3.605551275463989, 1e-12, "dznrm2 offset subset == sqrt(13)");
    }
}

int main(void) {
    srand(42);
    test_dznrm2_basic();
    print_test_summary("dznrm2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
