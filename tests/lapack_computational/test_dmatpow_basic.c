/* Test for dmatpow_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dmatpow_(int *n, double *a, int *lda, double *p, double *result, int *ldresult, int *info);

static void test_dmatpow_basic(void) {
    TEST_SUITE("dmatpow_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        double a[1] = {0.0};
        int lda = 1;
        double p = 2.0;
        double result[1] = {9.0};
        int ldresult = 1;
        int info = 99;

        dmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -1, "dmatpow_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double p = 2.0;
        double result[4] = {9.0, 9.0, 9.0, 9.0};
        int ldresult = 2;
        int info = 99;

        dmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -3, "dmatpow_ lda check returns -3");
    }

    TEST_CASE("rejects ldresult smaller than n");
    {
        int n = 2;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double p = 2.0;
        double result[2] = {9.0, 9.0};
        int ldresult = 1;
        int info = 99;

        dmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -6, "dmatpow_ ldresult check returns -6");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double p = 3.0;
        double result[4] = {9.0, 9.0, 9.0, 9.0};
        int ldresult = 2;
        int info = -1;

        dmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, 0, "dmatpow_ succeeds for valid inputs");
        ASSERT_EQ_DBL(result[0], 1.0, 1.0e-12, "dmatpow_ writes identity at (0,0)");
        ASSERT_EQ_DBL(result[1], 0.0, 1.0e-12, "dmatpow_ writes zero at (1,0)");
        ASSERT_EQ_DBL(result[2], 0.0, 1.0e-12, "dmatpow_ writes zero at (0,1)");
        ASSERT_EQ_DBL(result[3], 1.0, 1.0e-12, "dmatpow_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_dmatpow_basic();
    print_test_summary("dmatpow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
