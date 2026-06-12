/* Test for dkry_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dkry_(int *n, double *a, int *lda, double *x, int *incx, double *y, int *incy, int *k, double *aky,
                  int *ldaky, double *rcond, double *work, int *info);

static void test_dkry_basic(void) {
    TEST_SUITE("dkry_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        double a[1] = {0.0};
        int lda = 1;
        double x[1] = {1.0};
        int incx = 1;
        double y[1] = {2.0};
        int incy = 1;
        int k = 0;
        double aky[1] = {0.0};
        int ldaky = 1;
        double rcond = 0.0;
        double work[1] = {0.0};
        int info = 99;

        dkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -1, "dkry_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double x[2] = {1.0, 2.0};
        int incx = 1;
        double y[2] = {3.0, 4.0};
        int incy = 1;
        int k = 1;
        double aky[2] = {0.0, 0.0};
        int ldaky = 2;
        double rcond = 0.0;
        double work[1] = {0.0};
        int info = 99;

        dkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -3, "dkry_ lda check returns -3");
    }

    TEST_CASE("rejects negative k");
    {
        int n = 1;
        double a[1] = {0.0};
        int lda = 1;
        double x[1] = {1.0};
        int incx = 1;
        double y[1] = {2.0};
        int incy = 1;
        int k = -1;
        double aky[1] = {0.0};
        int ldaky = 1;
        double rcond = 0.0;
        double work[1] = {0.0};
        int info = 99;

        dkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -7, "dkry_ negative k returns -7");
    }

    TEST_CASE("copies x into Krylov columns");
    {
        int n = 2;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double x[2] = {1.0, 2.0};
        int incx = 1;
        double y[2] = {5.0, 6.0};
        int incy = 1;
        int k = 3;
        double aky[6] = {9.0, 9.0, 9.0, 9.0, 9.0, 9.0};
        int ldaky = 2;
        double rcond = 0.0;
        double work[2] = {0.0, 0.0};
        int info = -1;

        dkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, 0, "dkry_ succeeds for valid inputs");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dkry_ sets rcond to 1");
        ASSERT_EQ_DBL(aky[0], 1.0, 1.0e-12, "dkry_ stores x in first column row 0");
        ASSERT_EQ_DBL(aky[1], 2.0, 1.0e-12, "dkry_ stores x in first column row 1");
        ASSERT_EQ_DBL(aky[2], 1.0, 1.0e-12, "dkry_ stores x in second column row 0");
        ASSERT_EQ_DBL(aky[3], 2.0, 1.0e-12, "dkry_ stores x in second column row 1");
        ASSERT_EQ_DBL(aky[4], 9.0, 1.0e-12, "dkry_ leaves extra columns untouched row 0");
        ASSERT_EQ_DBL(aky[5], 9.0, 1.0e-12, "dkry_ leaves extra columns untouched row 1");
    }
}

int main(void) {
    srand(42);
    test_dkry_basic();
    print_test_summary("dkry_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
