/* Test for dmatexp_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dmatexp_(int *n, double *a, int *lda, double *expa, int *ldexpa, int *info);

static void test_dmatexp_basic(void) {
    TEST_SUITE("dmatexp_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        double a[1] = {0.0};
        int lda = 1;
        double expa[1] = {9.0};
        int ldexpa = 1;
        int info = 99;

        dmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -1, "dmatexp_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double expa[4] = {9.0, 9.0, 9.0, 9.0};
        int ldexpa = 2;
        int info = 99;

        dmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -3, "dmatexp_ lda check returns -3");
    }

    TEST_CASE("rejects ldexpa smaller than n");
    {
        int n = 2;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double expa[2] = {9.0, 9.0};
        int ldexpa = 1;
        int info = 99;

        dmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -5, "dmatexp_ ldexpa check returns -5");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double expa[4] = {9.0, 9.0, 9.0, 9.0};
        int ldexpa = 2;
        int info = -1;

        dmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, 0, "dmatexp_ succeeds for valid inputs");
        ASSERT_EQ_DBL(expa[0], 1.0, 1.0e-12, "dmatexp_ writes identity at (0,0)");
        ASSERT_EQ_DBL(expa[1], 0.0, 1.0e-12, "dmatexp_ writes zero at (1,0)");
        ASSERT_EQ_DBL(expa[2], 0.0, 1.0e-12, "dmatexp_ writes zero at (0,1)");
        ASSERT_EQ_DBL(expa[3], 1.0, 1.0e-12, "dmatexp_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_dmatexp_basic();
    print_test_summary("dmatexp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
