/* Test for smatexp_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void smatexp_(int *n, float *a, int *lda, float *expa, int *ldexpa, int *info);

static void test_smatexp_basic(void) {
    TEST_SUITE("smatexp_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        float a[1] = {0.0F};
        int lda = 1;
        float expa[1] = {9.0F};
        int ldexpa = 1;
        int info = 99;

        smatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -1, "smatexp_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float expa[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        int ldexpa = 2;
        int info = 99;

        smatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -3, "smatexp_ lda check returns -3");
    }

    TEST_CASE("rejects ldexpa smaller than n");
    {
        int n = 2;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lda = 2;
        float expa[2] = {9.0F, 9.0F};
        int ldexpa = 1;
        int info = 99;

        smatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -5, "smatexp_ ldexpa check returns -5");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float expa[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        int ldexpa = 2;
        int info = -1;

        smatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, 0, "smatexp_ succeeds for valid inputs");
        ASSERT_EQ_FLT(expa[0], 1.0F, 1.0e-6F, "smatexp_ writes identity at (0,0)");
        ASSERT_EQ_FLT(expa[1], 0.0F, 1.0e-6F, "smatexp_ writes zero at (1,0)");
        ASSERT_EQ_FLT(expa[2], 0.0F, 1.0e-6F, "smatexp_ writes zero at (0,1)");
        ASSERT_EQ_FLT(expa[3], 1.0F, 1.0e-6F, "smatexp_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_smatexp_basic();
    print_test_summary("smatexp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
