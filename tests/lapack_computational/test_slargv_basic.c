/* Tests for slargv_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slargv_(const int *n, float *x, const int *incx, float *y, const int *incy, float *c, const int *incc, float *s, const int *incs);

static void test_slargv_basic(void) {
    TEST_SUITE("slargv_ basic");

    TEST_CASE("Quick return leaves data unchanged");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        int incs = 1;
        float x[2] = {2.0F, 9.0F};
        float y[2] = {3.0F, 8.0F};
        float c[2] = {-1.0F, -1.0F};
        float s[2] = {-2.0F, -2.0F};

        slargv_(&n, x, &incx, y, &incy, c, &incc, s, &incs);

        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-6F, "slargv quick return x0");
        ASSERT_EQ_FLT(y[0], 3.0F, 1.0e-6F, "slargv quick return y0");
        ASSERT_EQ_FLT(c[0], -1.0F, 1.0e-6F, "slargv quick return c0");
        ASSERT_EQ_FLT(s[0], -2.0F, 1.0e-6F, "slargv quick return s0");
    }

    TEST_CASE("Single rotation matches 3-4-5 triangle");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        int incs = 1;
        float x[1] = {3.0F};
        float y[1] = {4.0F};
        float c[1] = {0.0F};
        float s[1] = {0.0F};

        slargv_(&n, x, &incx, y, &incy, c, &incc, s, &incs);

        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "slargv single r");
        ASSERT_EQ_FLT(y[0], 4.0F, 1.0e-6F, "slargv single keeps y");
        ASSERT_EQ_FLT(c[0], 0.6F, 1.0e-5F, "slargv single c");
        ASSERT_EQ_FLT(s[0], 0.8F, 1.0e-5F, "slargv single s");
    }

    TEST_CASE("Strided rotations update active lanes only");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int incc = 2;
        int incs = 2;
        float x[4] = {3.0F, 99.0F, 0.0F, 77.0F};
        float y[4] = {4.0F, 88.0F, 2.0F, 66.0F};
        float c[4] = {-1.0F, 55.0F, -1.0F, 44.0F};
        float s[4] = {-1.0F, 33.0F, -1.0F, 22.0F};

        slargv_(&n, x, &incx, y, &incy, c, &incc, s, &incs);

        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "slargv stride first r");
        ASSERT_EQ_FLT(c[0], 0.6F, 1.0e-5F, "slargv stride first c");
        ASSERT_EQ_FLT(s[0], 0.8F, 1.0e-5F, "slargv stride first s");
        ASSERT_EQ_FLT(y[0], 4.0F, 1.0e-6F, "slargv stride first keeps y");
        ASSERT_EQ_FLT(x[2], 2.0F, 1.0e-5F, "slargv stride second r");
        ASSERT_EQ_FLT(c[2], 0.0F, 1.0e-6F, "slargv stride second c");
        ASSERT_EQ_FLT(s[2], 1.0F, 1.0e-6F, "slargv stride second s");
        ASSERT_EQ_FLT(y[2], 2.0F, 1.0e-6F, "slargv stride second keeps y");
        ASSERT_EQ_FLT(x[1], 99.0F, 1.0e-6F, "slargv stride x padding");
        ASSERT_EQ_FLT(y[1], 88.0F, 1.0e-6F, "slargv stride y padding");
        ASSERT_EQ_FLT(c[1], 55.0F, 1.0e-6F, "slargv stride c padding");
        ASSERT_EQ_FLT(s[1], 33.0F, 1.0e-6F, "slargv stride s padding");
    }
}

int main(void) {
    srand(42);
    test_slargv_basic();
    print_test_summary("slargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
