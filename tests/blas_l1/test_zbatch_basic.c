/* Individual test for zbatch_ */
#include "../test_common.h"
#include <stdio.h>

static double _Complex zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

extern void zbatch_(const int *n, const double _Complex *alpha, const double _Complex *x, const int *incx,
                    double _Complex *y, const int *incy, const int *batch_count);

static void test_zbatch_basic(void) {
    TEST_CASE("zbatch: batch_count=2, n=2, alpha=1+0i");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex x[4] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0)};
        double _Complex y[4] = {zc(5.0, 0.0), zc(6.0, 0.0), zc(7.0, 0.0), zc(8.0, 0.0)};
        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - zc(6.0, 0.0)) < 1e-10, "zbatch y[0] mismatch");
        ASSERT_TRUE(cabs(y[1] - zc(8.0, 0.0)) < 1e-10, "zbatch y[1] mismatch");
        ASSERT_TRUE(cabs(y[2] - zc(10.0, 0.0)) < 1e-10, "zbatch y[2] mismatch");
        ASSERT_TRUE(cabs(y[3] - zc(12.0, 0.0)) < 1e-10, "zbatch y[3] mismatch");
    }

    TEST_CASE("zbatch: batch_count=1, n=1, alpha=1+1i");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 1;
        double _Complex alpha = zc(1.0, 1.0);
        double _Complex x[1] = {zc(1.0, 0.0)};
        double _Complex y[1] = {zc(2.0, 0.0)};
        /* (1+1i)*(1+0i) + (2+0i) = 1+1i + 2 = 3+1i */
        double _Complex expected = zc(3.0, 1.0);
        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - expected) < 1e-10, "zbatch alpha complex mismatch");
    }

    TEST_CASE("zbatch: batch_count=1, n=2, alpha=0+0i");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        int batch_count = 1;
        double _Complex alpha = zc(0.0, 0.0);
        double _Complex x[2] = {zc(1.0, 1.0), zc(2.0, 2.0)};
        double _Complex y[2] = {zc(3.0, 3.0), zc(4.0, 4.0)};
        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - zc(3.0, 3.0)) < 1e-10, "zbatch alpha=0 y[0] unchanged");
        ASSERT_TRUE(cabs(y[1] - zc(4.0, 4.0)) < 1e-10, "zbatch alpha=0 y[1] unchanged");
    }

    TEST_CASE("zbatch: non-unit increments preserve batch layout");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int batch_count = 2;
        double _Complex alpha = zc(1.0, 0.5);
        double _Complex x[8] = {zc(1.0, 0.0),  zc(99.0, 0.0), zc(2.0, 1.0), zc(98.0, 0.0),
                                zc(3.0, -1.0), zc(97.0, 0.0), zc(4.0, 0.0), zc(96.0, 0.0)};
        double _Complex y[8] = {zc(10.0, 0.0), zc(88.0, 0.0), zc(20.0, 0.0), zc(87.0, 0.0),
                                zc(30.0, 0.0), zc(86.0, 0.0), zc(40.0, 0.0), zc(85.0, 0.0)};

        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - zc(11.0, 0.5)) < 1e-10, "zbatch strided batch0 y[0]");
        ASSERT_TRUE(cabs(y[2] - zc(21.5, 2.0)) < 1e-10, "zbatch strided batch0 y[1]");
        ASSERT_TRUE(cabs(y[4] - zc(33.5, 0.5)) < 1e-10, "zbatch strided batch1 y[0]");
        ASSERT_TRUE(cabs(y[6] - zc(44.0, 2.0)) < 1e-10, "zbatch strided batch1 y[1]");
        ASSERT_TRUE(cabs(y[1] - zc(88.0, 0.0)) < 1e-10, "zbatch guard y[1]");
        ASSERT_TRUE(cabs(y[3] - zc(87.0, 0.0)) < 1e-10, "zbatch guard y[3]");
        ASSERT_TRUE(cabs(y[5] - zc(86.0, 0.0)) < 1e-10, "zbatch guard y[5]");
        ASSERT_TRUE(cabs(y[7] - zc(85.0, 0.0)) < 1e-10, "zbatch guard y[7]");
    }

    TEST_CASE("zbatch: zero batch leaves y unchanged");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        int batch_count = 0;
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex x[2] = {zc(1.0, 1.0), zc(2.0, 2.0)};
        double _Complex y[2] = {zc(3.0, 3.0), zc(4.0, 4.0)};

        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - zc(3.0, 3.0)) < 1e-10, "zbatch zero batch y[0] unchanged");
        ASSERT_TRUE(cabs(y[1] - zc(4.0, 4.0)) < 1e-10, "zbatch zero batch y[1] unchanged");
    }
}

int main(void) {
    test_zbatch_basic();
    print_test_summary("zbatch_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
