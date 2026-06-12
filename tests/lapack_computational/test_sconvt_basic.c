/* Test for sconvt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sconvt_(int *n, float *x, int *incx, float *h, int *inch, float *y, int *incy, int *info);

static void test_sconvt_basic(void) {
    TEST_SUITE("sconvt_ basic");

    TEST_CASE("validates n inch and incy");
    {
        int n = -1;
        int incx = 1;
        int inch = 1;
        int incy = 1;
        int info = 0;
        float x[1] = {1.0F};
        float h[1] = {2.0F};
        float y[1] = {9.0F};

        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-1, info, "sconvt_ reports negative n");
        ASSERT_EQ_FLT(y[0], 9.0F, 0.0F, "sconvt_ preserves output after n error");

        n = 1;
        inch = 0;
        info = 0;
        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-5, info, "sconvt_ reports invalid inch");
        ASSERT_EQ_FLT(y[0], 9.0F, 0.0F, "sconvt_ preserves output after inch error");

        inch = 1;
        incy = 0;
        info = 0;
        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-7, info, "sconvt_ reports invalid incy");
        ASSERT_EQ_FLT(y[0], 9.0F, 0.0F, "sconvt_ preserves output after incy error");
    }

    TEST_CASE("rejects nonpositive incx");
    {
        int n = 2;
        int incx = 0;
        int inch = 1;
        int incy = 1;
        int info = 0;
        float x[2] = {1.0F, 2.0F};
        float h[2] = {1.0F, 2.0F};
        float y[1] = {9.0F};

        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(-3, info, "sconvt_ reports invalid incx");
        ASSERT_EQ_FLT(y[0], 9.0F, 0.0F, "sconvt_ leaves output untouched after incx error");
    }

    TEST_CASE("quick-return with n=0 leaves output untouched when strides are valid");
    {
        int n = 0;
        int incx = 1;
        int inch = 1;
        int incy = 1;
        int info = -1;
        float x[1] = {3.0F};
        float h[1] = {4.0F};
        float y[1] = {7.0F};

        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(0, info, "sconvt_ quick return succeeds");
        ASSERT_EQ_FLT(y[0], 7.0F, 0.0F, "sconvt_ quick return preserves output");
    }

    TEST_CASE("marks iterates as converged when they are identical");
    {
        int n = 3;
        int incx = 1;
        int inch = 1;
        int incy = 1;
        int info = -1;
        float x[3] = {1.0F, -2.0F, 3.0F};
        float h[3] = {1.0F, -2.0F, 3.0F};
        float y[1] = {-1.0F};

        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(0, info, "sconvt_ converged case succeeds");
        ASSERT_EQ_FLT(y[0], 0.0F, 0.0F, "sconvt_ marks identical iterates as converged");
    }

    TEST_CASE("marks iterates as not converged when the relative change is large");
    {
        int n = 2;
        int incx = 2;
        int inch = 2;
        int incy = 1;
        int info = -1;
        float x[4] = {1.0F, 99.0F, 0.0F, 77.0F};
        float h[4] = {0.0F, 88.0F, 0.0F, 66.0F};
        float y[1] = {-1.0F};

        sconvt_(&n, x, &incx, h, &inch, y, &incy, &info);

        ASSERT_EQ_INT(0, info, "sconvt_ non-converged case succeeds");
        ASSERT_EQ_FLT(y[0], 1.0F, 0.0F, "sconvt_ marks large relative change as not converged");
    }
}

int main(void) {
    srand(42);
    test_sconvt_basic();
    print_test_summary("sconvt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
