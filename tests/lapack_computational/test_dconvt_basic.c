/* Test for dconvt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dconvt_(int *n, double *x, int *incx, double *h, int *inch, double *y, int *incy, int *info);

static void test_dconvt_basic(void) {
    TEST_SUITE("dconvt_ basic");

    TEST_CASE("validates n inch and incy");
    {
        int n = -1;
        int incx = 1;
        int inch = 1;
        int incy = 1;
        int info = 0;
        double x[1] = {1.0};
        double h[1] = {2.0};
        double y[1] = {9.0};

        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-1, info, "dconvt_ reports negative n");
        ASSERT_EQ_DBL(y[0], 9.0, 0.0, "dconvt_ preserves output after n error");

        n = 1;
        inch = 0;
        info = 0;
        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-5, info, "dconvt_ reports invalid inch");
        ASSERT_EQ_DBL(y[0], 9.0, 0.0, "dconvt_ preserves output after inch error");

        inch = 1;
        incy = 0;
        info = 0;
        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-7, info, "dconvt_ reports invalid incy");
        ASSERT_EQ_DBL(y[0], 9.0, 0.0, "dconvt_ preserves output after incy error");
    }

    TEST_CASE("rejects nonpositive incx");
    {
        int n = 2;
        int incx = 0;
        int inch = 1;
        int incy = 1;
        int info = 0;
        double x[2] = {1.0, 2.0};
        double h[2] = {1.0, 2.0};
        double y[1] = {9.0};

        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-3, info, "dconvt_ reports invalid incx");
        ASSERT_EQ_DBL(y[0], 9.0, 0.0, "dconvt_ leaves output untouched after incx error");
    }

    TEST_CASE("quick-return with n=0 leaves output untouched when strides are valid");
    {
        int n = 0;
        int incx = 1;
        int inch = 1;
        int incy = 1;
        int info = -1;
        double x[1] = {3.0};
        double h[1] = {4.0};
        double y[1] = {7.0};

        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(0, info, "dconvt_ quick return succeeds");
        ASSERT_EQ_DBL(y[0], 7.0, 0.0, "dconvt_ quick return preserves output");
    }

    TEST_CASE("marks iterates as converged when they are identical");
    {
        int n = 3;
        int incx = 1;
        int inch = 1;
        int incy = 1;
        int info = -1;
        double x[3] = {1.0, -2.0, 3.0};
        double h[3] = {1.0, -2.0, 3.0};
        double y[1] = {-1.0};

        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(0, info, "dconvt_ converged case succeeds");
        ASSERT_EQ_DBL(y[0], 0.0, 0.0, "dconvt_ marks identical iterates as converged");
    }

    TEST_CASE("marks iterates as not converged when the relative change is large");
    {
        int n = 2;
        int incx = 2;
        int inch = 2;
        int incy = 1;
        int info = -1;
        double x[4] = {1.0, 99.0, 0.0, 77.0};
        double h[4] = {0.0, 88.0, 0.0, 66.0};
        double y[1] = {-1.0};

        dconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(0, info, "dconvt_ non-converged case succeeds");
        ASSERT_EQ_DBL(y[0], 1.0, 0.0, "dconvt_ marks large relative change as not converged");
    }
}

int main(void) {
    srand(42);
    test_dconvt_basic();
    print_test_summary("dconvt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
