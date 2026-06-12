/* Test for dlll_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlll_(int *m, int *n, double *a, int *lda, int *r, double *s, double *u, int *ldu, double *v, int *ldv,
                  int *info);

static void test_dlll_basic(void) {
    TEST_SUITE("dlll_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        double a[1] = {0.0};
        int lda = 1;
        int r = 0;
        double s[1] = {7.0};
        double u[1] = {0.0};
        int ldu = 1;
        double v[1] = {0.0};
        int ldv = 1;
        int info = 99;

        dlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "dlll_ negative m returns -1");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1;
        int n = -1;
        double a[1] = {0.0};
        int lda = 1;
        int r = 0;
        double s[1] = {7.0};
        double u[1] = {0.0};
        int ldu = 1;
        double v[1] = {0.0};
        int ldv = 1;
        int info = 99;

        dlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -2, "dlll_ negative n returns -2");
    }

    TEST_CASE("rejects lda smaller than m");
    {
        int m = 2;
        int n = 1;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        int r = 0;
        double s[1] = {7.0};
        double u[2] = {0.0, 0.0};
        int ldu = 2;
        double v[1] = {0.0};
        int ldv = 1;
        int info = 99;

        dlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -4, "dlll_ lda check returns -4");
    }

    TEST_CASE("rejects invalid rank");
    {
        int m = 2;
        int n = 3;
        double a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        int r = 3;
        double s[3] = {7.0, 8.0, 9.0};
        double u[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int ldu = 2;
        double v[9] = {0.0};
        int ldv = 3;
        int info = 99;

        dlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, -5, "dlll_ invalid rank returns -5");
    }

    TEST_CASE("zeros first r singular values");
    {
        int m = 3;
        int n = 2;
        double a[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        int lda = 3;
        int r = 2;
        double s[3] = {7.0, 8.0, 9.0};
        double u[6] = {0.0};
        int ldu = 3;
        double v[4] = {0.0};
        int ldv = 2;
        int info = -1;

        dlll_(&m, &n, a, &lda, &r, s, u, &ldu, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "dlll_ succeeds for valid inputs");
        ASSERT_EQ_DBL(s[0], 0.0, 1.0e-12, "dlll_ zeros first singular value");
        ASSERT_EQ_DBL(s[1], 0.0, 1.0e-12, "dlll_ zeros second singular value");
        ASSERT_EQ_DBL(s[2], 9.0, 1.0e-12, "dlll_ leaves later singular values untouched");
    }
}

int main(void) {
    srand(42);
    test_dlll_basic();
    print_test_summary("dlll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
