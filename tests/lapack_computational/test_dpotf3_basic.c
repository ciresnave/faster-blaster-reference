/* Test for dpotf3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpotf3_(const char *uplo, const int *n, double *A, const int *lda, int *info);

static void test_dpotf3_basic(void) {
    TEST_SUITE("dpotf3_ basic");

    TEST_CASE("rejects invalid uplo");
    {
        char uplo = 'N';
        int n = 1;
        int lda = 1;
        int info = 0;
        double a[1] = {4.0};

        dpotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-1, info, "dpotf3_ invalid uplo info");
        ASSERT_EQ_DBL(a[0], 4.0, 0.0, "dpotf3_ leaves A untouched after uplo error");
    }

    TEST_CASE("n=0 quick return preserves the matrix");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int info = -1;
        double a[1] = {7.0};

        dpotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotf3_ quick return succeeds");
        ASSERT_EQ_DBL(a[0], 7.0, 0.0, "dpotf3_ quick return preserves A");
    }

    TEST_CASE("forwards lower-triangular factorization to dpotrf");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        double a[4] = {4.0, 2.0, 9.0, 3.0};

        dpotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotf3_ lower SPD case succeeds");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotf3_ lower L(0,0)");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0E-12, "dpotf3_ lower L(1,0)");
        ASSERT_EQ_DBL(a[2], 9.0, 0.0, "dpotf3_ lower leaves upper padding untouched");
        ASSERT_EQ_DBL(a[3], 1.4142135623730951, 1.0E-12, "dpotf3_ lower L(1,1)");
    }

    TEST_CASE("forwards upper-triangular factorization to dpotrf");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        double a[4] = {4.0, 9.0, 2.0, 3.0};

        dpotf3_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dpotf3_ upper SPD case succeeds");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotf3_ upper U(0,0)");
        ASSERT_EQ_DBL(a[1], 9.0, 0.0, "dpotf3_ upper leaves lower padding untouched");
        ASSERT_EQ_DBL(a[2], 1.0, 1.0E-12, "dpotf3_ upper U(0,1)");
        ASSERT_EQ_DBL(a[3], 1.4142135623730951, 1.0E-12, "dpotf3_ upper U(1,1)");
    }
}

int main(void) {
    srand(42);
    test_dpotf3_basic();
    print_test_summary("dpotf3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
