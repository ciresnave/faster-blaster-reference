/* Test for spotfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spotfb_(const char *uplo, const int *n, const int *nb, float *A, const int *lda, int *info);

static void test_spotfb_basic(void) {
    TEST_SUITE("spotfb_ basic");

    TEST_CASE("quick return with nonpositive block size leaves the matrix unchanged");
    {
        char uplo = 'L';
        int n = 2;
        int nb = 0;
        int lda = 2;
        int info = -1;
        float a[4] = {4.0F, 2.0F, 9.0F, 3.0F};

        spotfb_(&uplo, &n, &nb, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotfb_ quick return succeeds");
        ASSERT_EQ_FLT(a[0], 4.0F, 0.0F, "spotfb_ quick return preserves A(0,0)");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "spotfb_ quick return preserves A(1,0)");
        ASSERT_EQ_FLT(a[2], 9.0F, 0.0F, "spotfb_ quick return preserves A(0,1)");
        ASSERT_EQ_FLT(a[3], 3.0F, 0.0F, "spotfb_ quick return preserves A(1,1)");
    }

    TEST_CASE("full block size forwards the whole factorization to spotrf");
    {
        char uplo = 'L';
        int n = 2;
        int nb = 2;
        int lda = 2;
        int info = -1;
        float a[4] = {4.0F, 2.0F, 9.0F, 3.0F};

        spotfb_(&uplo, &n, &nb, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotfb_ full-block factorization succeeds");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotfb_ full block L(0,0)");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0E-6F, "spotfb_ full block L(1,0)");
        ASSERT_EQ_FLT(a[2], 9.0F, 0.0F, "spotfb_ full block leaves upper padding untouched");
        ASSERT_EQ_FLT(a[3], 1.41421356F, 1.0E-5F, "spotfb_ full block L(1,1)");
    }

    TEST_CASE("unit block size factors diagonal 1x1 blocks independently");
    {
        char uplo = 'L';
        int n = 2;
        int nb = 1;
        int lda = 2;
        int info = -1;
        float a[4] = {4.0F, 2.0F, 9.0F, 9.0F};

        spotfb_(&uplo, &n, &nb, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotfb_ unit-block factorization succeeds");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotfb_ unit block sqrt on first diagonal");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "spotfb_ unit block leaves off-diagonal entry untouched");
        ASSERT_EQ_FLT(a[3], 3.0F, 1.0E-6F, "spotfb_ unit block sqrt on second diagonal");
    }
}

int main(void) {
    srand(42);
    test_spotfb_basic();
    print_test_summary("spotfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
