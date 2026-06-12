/* Test for dcher2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dcher2_(char *uplo, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda);

static void test_dcher2_basic(void) {
    TEST_SUITE("dcher2_ basic");

    TEST_CASE("n<=0 leaves matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        double alpha = 2.0;
        double x[1] = {3.0};
        int incx = 1;
        double y[1] = {4.0};
        int incy = 1;
        double a[1] = {7.0};
        int lda = 1;

        dcher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_EQ_DBL(7.0, a[0], 0.0, "dcher2_ n<=0 preserves a");
    }

    TEST_CASE("alpha=0 leaves matrix unchanged");
    {
        char uplo = 'L';
        int n = 2;
        double alpha = 0.0;
        double x[2] = {1.0, 2.0};
        int incx = 1;
        double y[2] = {3.0, 4.0};
        int incy = 1;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        int lda = 2;

        dcher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_EQ_DBL(1.0, a[0], 0.0, "dcher2_ alpha=0 a[0]");
        ASSERT_EQ_DBL(2.0, a[1], 0.0, "dcher2_ alpha=0 a[1]");
        ASSERT_EQ_DBL(3.0, a[2], 0.0, "dcher2_ alpha=0 a[2]");
        ASSERT_EQ_DBL(4.0, a[3], 0.0, "dcher2_ alpha=0 a[3]");
    }

    TEST_CASE("upper update touches only upper triangle");
    {
        char uplo = 'u';
        int n = 3;
        double alpha = 2.0;
        double x[3] = {1.0, 2.0, 3.0};
        int incx = 1;
        double y[3] = {4.0, 5.0, 6.0};
        int incy = 1;
        double a[9] = {10.0, 11.0, 12.0, 20.0, 21.0, 22.0, 30.0, 31.0, 32.0};
        int lda = 3;

        dcher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);

        ASSERT_EQ_DBL(26.0, a[0], 0.0, "dcher2_ upper a(0,0)");
        ASSERT_EQ_DBL(11.0, a[1], 0.0, "dcher2_ upper preserves a(1,0)");
        ASSERT_EQ_DBL(12.0, a[2], 0.0, "dcher2_ upper preserves a(2,0)");
        ASSERT_EQ_DBL(46.0, a[3], 0.0, "dcher2_ upper a(0,1)");
        ASSERT_EQ_DBL(61.0, a[4], 0.0, "dcher2_ upper a(1,1)");
        ASSERT_EQ_DBL(22.0, a[5], 0.0, "dcher2_ upper preserves a(2,1)");
        ASSERT_EQ_DBL(66.0, a[6], 0.0, "dcher2_ upper a(0,2)");
        ASSERT_EQ_DBL(85.0, a[7], 0.0, "dcher2_ upper a(1,2)");
        ASSERT_EQ_DBL(104.0, a[8], 0.0, "dcher2_ upper a(2,2)");
    }

    TEST_CASE("lower update respects strides and touches only lower triangle");
    {
        char uplo = 'L';
        int n = 3;
        double alpha = 0.5;
        double x[5] = {1.0, 99.0, 2.0, 99.0, 3.0};
        int incx = 2;
        double y[5] = {4.0, 88.0, 5.0, 88.0, 6.0};
        int incy = 2;
        double a[9] = {10.0, 11.0, 12.0, 20.0, 21.0, 22.0, 30.0, 31.0, 32.0};
        int lda = 3;

        dcher2_(&uplo, &n, &alpha, x, &incx, y, &incy, a, &lda);

        ASSERT_EQ_DBL(14.0, a[0], 0.0, "dcher2_ lower a(0,0)");
        ASSERT_EQ_DBL(17.5, a[1], 0.0, "dcher2_ lower a(1,0)");
        ASSERT_EQ_DBL(21.0, a[2], 0.0, "dcher2_ lower a(2,0)");
        ASSERT_EQ_DBL(20.0, a[3], 0.0, "dcher2_ lower preserves a(0,1)");
        ASSERT_EQ_DBL(31.0, a[4], 0.0, "dcher2_ lower a(1,1)");
        ASSERT_EQ_DBL(35.5, a[5], 0.0, "dcher2_ lower a(2,1)");
        ASSERT_EQ_DBL(30.0, a[6], 0.0, "dcher2_ lower preserves a(0,2)");
        ASSERT_EQ_DBL(31.0, a[7], 0.0, "dcher2_ lower preserves a(1,2)");
        ASSERT_EQ_DBL(50.0, a[8], 0.0, "dcher2_ lower a(2,2)");
    }
}

int main(void) {
    srand(42);
    test_dcher2_basic();
    print_test_summary("dcher2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
