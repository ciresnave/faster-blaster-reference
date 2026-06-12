/* Test for dorber_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dorber_(int *m, int *n, double *a, int *lda, double *b, double *x, double *itol, int *niter, double *residual, double *info);

static void test_dorber_basic(void) {
    TEST_SUITE("dorber_ basic");

    TEST_CASE("invalid dimensions report the documented argument index through info");
    {
        int m = -1;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        double b[1] = {2.0};
        double x[1] = {3.0};
        double itol = 1.0E-12;
        int niter = 1;
        double residual = -1.0;
        double info = 0.0;

        dorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);
        ASSERT_EQ_DBL(info, -1.0, 0.0, "dorber_ negative m info");

        m = 1;
        n = 2;
        info = 0.0;
        dorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);
        ASSERT_EQ_DBL(info, -2.0, 0.0, "dorber_ n greater than m info");

        n = 1;
        lda = 0;
        info = 0.0;
        dorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);
        ASSERT_EQ_DBL(info, -4.0, 0.0, "dorber_ short lda info");
    }

    TEST_CASE("empty system returns zero residual and preserves x storage when n is zero");
    {
        int m = 0;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        double b[1] = {2.0};
        double x[1] = {3.0};
        double itol = 1.0E-12;
        int niter = 5;
        double residual = -1.0;
        double info = -1.0;

        dorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);

        ASSERT_EQ_DBL(info, 0.0, 0.0, "dorber_ empty system info");
        ASSERT_EQ_DBL(residual, 0.0, 0.0, "dorber_ empty system residual");
        ASSERT_EQ_DBL(x[0], 3.0, 0.0, "dorber_ empty system preserves x storage");
    }

    TEST_CASE("diagonal system converges in one Jacobi-like iteration");
    {
        int m = 2;
        int n = 2;
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double b[2] = {4.0, 8.0};
        double x[2] = {9.0, 9.0};
        double itol = 0.0;
        int niter = 1;
        double residual = -1.0;
        double info = -1.0;

        dorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);

        ASSERT_EQ_DBL(info, 0.0, 0.0, "dorber_ diagonal solve info");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0E-12, "dorber_ diagonal solve x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0E-12, "dorber_ diagonal solve x[1]");
        ASSERT_EQ_DBL(residual, 0.0, 1.0E-12, "dorber_ diagonal solve residual");
    }
}

int main(void) {
    srand(42);
    test_dorber_basic();
    print_test_summary("dorber_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
