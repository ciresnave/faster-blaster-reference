/* Test for dpotfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpotfb_(const char *uplo, const int *n, const int *nb, double *A, const int *lda, int *info);

static void test_dpotfb_basic(void) {
    TEST_SUITE("dpotfb_ basic");

    TEST_CASE("quick return with nonpositive block size leaves the matrix unchanged");
    {
        char uplo = 'L';
        int n = 2;
        int nb = 0;
        int lda = 2;
        int info = -1;
        double a[4] = {4.0, 2.0, 9.0, 3.0};

        dpotfb_(&uplo, &n, &nb, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotfb_ quick return succeeds");
        ASSERT_EQ_DBL(a[0], 4.0, 0.0, "dpotfb_ quick return preserves A(0,0)");
        ASSERT_EQ_DBL(a[1], 2.0, 0.0, "dpotfb_ quick return preserves A(1,0)");
        ASSERT_EQ_DBL(a[2], 9.0, 0.0, "dpotfb_ quick return preserves A(0,1)");
        ASSERT_EQ_DBL(a[3], 3.0, 0.0, "dpotfb_ quick return preserves A(1,1)");
    }

    TEST_CASE("full block size forwards the whole factorization to dpotrf");
    {
        char uplo = 'L';
        int n = 2;
        int nb = 2;
        int lda = 2;
        int info = -1;
        double a[4] = {4.0, 2.0, 9.0, 3.0};

        dpotfb_(&uplo, &n, &nb, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotfb_ full-block factorization succeeds");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotfb_ full block L(0,0)");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0E-12, "dpotfb_ full block L(1,0)");
        ASSERT_EQ_DBL(a[2], 9.0, 0.0, "dpotfb_ full block leaves upper padding untouched");
        ASSERT_EQ_DBL(a[3], 1.4142135623730951, 1.0E-12, "dpotfb_ full block L(1,1)");
    }

    TEST_CASE("unit block size factors diagonal 1x1 blocks independently");
    {
        char uplo = 'L';
        int n = 2;
        int nb = 1;
        int lda = 2;
        int info = -1;
        double a[4] = {4.0, 2.0, 9.0, 9.0};

        dpotfb_(&uplo, &n, &nb, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotfb_ unit-block factorization succeeds");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotfb_ unit block sqrt on first diagonal");
        ASSERT_EQ_DBL(a[1], 2.0, 0.0, "dpotfb_ unit block leaves off-diagonal entry untouched");
        ASSERT_EQ_DBL(a[3], 3.0, 1.0E-12, "dpotfb_ unit block sqrt on second diagonal");
    }
}

int main(void) {
    srand(42);
    test_dpotfb_basic();
    print_test_summary("dpotfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
