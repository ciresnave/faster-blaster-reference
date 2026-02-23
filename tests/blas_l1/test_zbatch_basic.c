/* Individual test for zbatch_ */
#include "../test_common.h"
#include <stdio.h>

extern void zbatch_(const int *n, const double _Complex *alpha, const double _Complex *x, const int *incx,
                    double _Complex *y, const int *incy, const int *batch_count);

static void test_zbatch_basic(void) {
    TEST_CASE("zbatch: batch_count=2, n=2, alpha=1+0i");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 2;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex x[4] = {1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I, 3.0 + 0.0 * _Complex_I,
                                4.0 + 0.0 * _Complex_I};
        double _Complex y[4] = {5.0 + 0.0 * _Complex_I, 6.0 + 0.0 * _Complex_I, 7.0 + 0.0 * _Complex_I,
                                8.0 + 0.0 * _Complex_I};
        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - (6.0 + 0.0 * _Complex_I)) < 1e-10, "zbatch y[0] mismatch");
        ASSERT_TRUE(cabs(y[1] - (8.0 + 0.0 * _Complex_I)) < 1e-10, "zbatch y[1] mismatch");
        ASSERT_TRUE(cabs(y[2] - (10.0 + 0.0 * _Complex_I)) < 1e-10, "zbatch y[2] mismatch");
        ASSERT_TRUE(cabs(y[3] - (12.0 + 0.0 * _Complex_I)) < 1e-10, "zbatch y[3] mismatch");
    }

    TEST_CASE("zbatch: batch_count=1, n=1, alpha=1+1i");
    {
        int n = 1, incx = 1, incy = 1, batch_count = 1;
        double _Complex alpha = 1.0 + 1.0 * _Complex_I;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {2.0 + 0.0 * _Complex_I};
        /* (1+1i)*(1+0i) + (2+0i) = 1+1i + 2 = 3+1i */
        double _Complex expected = 3.0 + 1.0 * _Complex_I;
        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - expected) < 1e-10, "zbatch alpha complex mismatch");
    }

    TEST_CASE("zbatch: batch_count=1, n=2, alpha=0+0i");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 1;
        double _Complex alpha = 0.0 + 0.0 * _Complex_I;
        double _Complex x[2] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I};
        double _Complex y[2] = {3.0 + 3.0 * _Complex_I, 4.0 + 4.0 * _Complex_I};
        zbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(cabs(y[0] - (3.0 + 3.0 * _Complex_I)) < 1e-10, "zbatch alpha=0 y[0] unchanged");
        ASSERT_TRUE(cabs(y[1] - (4.0 + 4.0 * _Complex_I)) < 1e-10, "zbatch alpha=0 y[1] unchanged");
    }
}

int main(void) {
    test_zbatch_basic();
    print_test_summary("zbatch_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
