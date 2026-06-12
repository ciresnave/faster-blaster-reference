/* Test for smatpow_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void smatpow_(int *n, float *a, int *lda, float *p, float *result, int *ldresult, int *info);

static void test_smatpow_basic(void) {
    TEST_SUITE("smatpow_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        float a[1] = {0.0F};
        int lda = 1;
        float p = 2.0F;
        float result[1] = {9.0F};
        int ldresult = 1;
        int info = 99;

        smatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -1, "smatpow_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float p = 2.0F;
        float result[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        int ldresult = 2;
        int info = 99;

        smatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -3, "smatpow_ lda check returns -3");
    }

    TEST_CASE("rejects ldresult smaller than n");
    {
        int n = 2;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lda = 2;
        float p = 2.0F;
        float result[2] = {9.0F, 9.0F};
        int ldresult = 1;
        int info = 99;

        smatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -6, "smatpow_ ldresult check returns -6");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float p = 3.0F;
        float result[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        int ldresult = 2;
        int info = -1;

        smatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, 0, "smatpow_ succeeds for valid inputs");
        ASSERT_EQ_FLT(result[0], 1.0F, 1.0e-6F, "smatpow_ writes identity at (0,0)");
        ASSERT_EQ_FLT(result[1], 0.0F, 1.0e-6F, "smatpow_ writes zero at (1,0)");
        ASSERT_EQ_FLT(result[2], 0.0F, 1.0e-6F, "smatpow_ writes zero at (0,1)");
        ASSERT_EQ_FLT(result[3], 1.0F, 1.0e-6F, "smatpow_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_smatpow_basic();
    print_test_summary("smatpow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
