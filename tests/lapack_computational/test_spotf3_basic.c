/* Test for spotf3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spotf3_(const char *uplo, const int *n, float *A, const int *lda, int *info);

static void test_spotf3_basic(void) {
    TEST_SUITE("spotf3_ basic");

    TEST_CASE("rejects invalid uplo");
    {
        char uplo = 'N';
        int n = 1;
        int lda = 1;
        int info = 0;
        float a[1] = {4.0F};

        spotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-1, info, "spotf3_ invalid uplo info");
        ASSERT_EQ_FLT(a[0], 4.0F, 0.0F, "spotf3_ leaves A untouched after uplo error");
    }

    TEST_CASE("n=0 quick return preserves the matrix");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        float a[1] = {7.0F};

        spotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotf3_ quick return succeeds");
        ASSERT_EQ_FLT(a[0], 7.0F, 0.0F, "spotf3_ quick return preserves A");
    }

    TEST_CASE("forwards lower-triangular factorization to spotrf");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        float a[4] = {4.0F, 2.0F, 9.0F, 3.0F};

        spotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotf3_ lower SPD case succeeds");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotf3_ lower L(0,0)");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0E-6F, "spotf3_ lower L(1,0)");
        ASSERT_EQ_FLT(a[2], 9.0F, 0.0F, "spotf3_ lower leaves upper padding untouched");
        ASSERT_EQ_FLT(a[3], 1.41421356F, 1.0E-5F, "spotf3_ lower L(1,1)");
    }

    TEST_CASE("forwards upper-triangular factorization to spotrf");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        float a[4] = {4.0F, 9.0F, 2.0F, 3.0F};

        spotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "spotf3_ upper SPD case succeeds");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotf3_ upper U(0,0)");
        ASSERT_EQ_FLT(a[1], 9.0F, 0.0F, "spotf3_ upper leaves lower padding untouched");
        ASSERT_EQ_FLT(a[2], 1.0F, 1.0E-6F, "spotf3_ upper U(0,1)");
        ASSERT_EQ_FLT(a[3], 1.41421356F, 1.0E-5F, "spotf3_ upper U(1,1)");
    }
}

int main(void) {
    srand(42);
    test_spotf3_basic();
    print_test_summary("spotf3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
