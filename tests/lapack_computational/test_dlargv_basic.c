/* Tests for dlargv_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlargv_(const int *n, double *x, const int *incx, double *y, const int *incy, double *c, const int *incc, double *s, const int *incs);

static void test_dlargv_basic(void) {
    TEST_SUITE("dlargv_ basic");

    TEST_CASE("Quick return leaves data unchanged");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        int incs = 1;
        double x[2] = {2.0, 9.0};
        double y[2] = {3.0, 8.0};
        double c[2] = {-1.0, -1.0};
        double s[2] = {-2.0, -2.0};

        dlargv_(&n, x, &incx, y, &incy, c, &incc, s, &incs);

        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dlargv quick return x0");
        ASSERT_EQ_DBL(y[0], 3.0, 1.0e-12, "dlargv quick return y0");
        ASSERT_EQ_DBL(c[0], -1.0, 1.0e-12, "dlargv quick return c0");
        ASSERT_EQ_DBL(s[0], -2.0, 1.0e-12, "dlargv quick return s0");
    }

    TEST_CASE("Single rotation matches 3-4-5 triangle");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        int incs = 1;
        double x[1] = {3.0};
        double y[1] = {4.0};
        double c[1] = {0.0};
        double s[1] = {0.0};

        dlargv_(&n, x, &incx, y, &incy, c, &incc, s, &incs);

        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "dlargv single r");
        ASSERT_EQ_DBL(y[0], 4.0, 1.0e-12, "dlargv single keeps y");
        ASSERT_EQ_DBL(c[0], 0.6, 1.0e-12, "dlargv single c");
        ASSERT_EQ_DBL(s[0], 0.8, 1.0e-12, "dlargv single s");
    }

    TEST_CASE("Strided rotations update active lanes only");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int incc = 2;
        int incs = 2;
        double x[4] = {3.0, 99.0, 0.0, 77.0};
        double y[4] = {4.0, 88.0, 2.0, 66.0};
        double c[4] = {-1.0, 55.0, -1.0, 44.0};
        double s[4] = {-1.0, 33.0, -1.0, 22.0};

        dlargv_(&n, x, &incx, y, &incy, c, &incc, s, &incs);

        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "dlargv stride first r");
        ASSERT_EQ_DBL(c[0], 0.6, 1.0e-12, "dlargv stride first c");
        ASSERT_EQ_DBL(s[0], 0.8, 1.0e-12, "dlargv stride first s");
        ASSERT_EQ_DBL(y[0], 4.0, 1.0e-12, "dlargv stride first keeps y");
        ASSERT_EQ_DBL(x[2], 2.0, 1.0e-12, "dlargv stride second r");
        ASSERT_EQ_DBL(c[2], 0.0, 1.0e-12, "dlargv stride second c");
        ASSERT_EQ_DBL(s[2], 1.0, 1.0e-12, "dlargv stride second s");
        ASSERT_EQ_DBL(y[2], 2.0, 1.0e-12, "dlargv stride second keeps y");
        ASSERT_EQ_DBL(x[1], 99.0, 1.0e-12, "dlargv stride x padding");
        ASSERT_EQ_DBL(y[1], 88.0, 1.0e-12, "dlargv stride y padding");
        ASSERT_EQ_DBL(c[1], 55.0, 1.0e-12, "dlargv stride c padding");
        ASSERT_EQ_DBL(s[1], 33.0, 1.0e-12, "dlargv stride s padding");
    }
}

int main(void) {
    srand(42);
    test_dlargv_basic();
    print_test_summary("dlargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
