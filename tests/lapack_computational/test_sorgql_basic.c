/* Tests for sorgql_ - single-precision generate Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void sorgql_(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work,
                    const int *lwork, int *info);

static void test_sorgql_basic(void) {
    TEST_SUITE("sorgql_ basic");

    TEST_CASE("m=0 quick return");
    {
        int m = 0, n = 0, k = 0, lda = 1, lwork = 1, info = -1;
        float work[1];
        sorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgql_: m=0 info");
    }

    TEST_CASE("k=0 generates identity");
    {
        int m = 3, n = 3, k = 0, lda = 3, lwork = 64, info = -1;
        float A[9] = {0};
        float work[64];
        sorgql_(&m, &n, &k, A, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgql_: k=0 info");
        ASSERT_EQ_FLT(A[0], 1.0F, 1.0e-6F, "sorgql_: k=0 A(0,0)=1");
        ASSERT_EQ_FLT(A[4], 1.0F, 1.0e-6F, "sorgql_: k=0 A(1,1)=1");
        ASSERT_EQ_FLT(A[8], 1.0F, 1.0e-6F, "sorgql_: k=0 A(2,2)=1");
        ASSERT_EQ_FLT(A[1], 0.0F, 1.0e-6F, "sorgql_: k=0 A(1,0)=0");
    }

    TEST_CASE("invalid m returns info=-1");
    {
        int m = -1, n = 0, k = 0, lda = 1, lwork = 1, info = 0;
        float work[1];
        sorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sorgql_: negative m info");
    }

    TEST_CASE("n > m returns info=-2");
    {
        int m = 2, n = 3, k = 0, lda = 2, lwork = 1, info = 0;
        float work[1];
        sorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "sorgql_: n>m info");
    }

    TEST_CASE("k > n returns info=-3");
    {
        int m = 3, n = 2, k = 3, lda = 3, lwork = 1, info = 0;
        float work[1];
        sorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, "sorgql_: k>n info");
    }
}

int main(void) {
    srand(42);
    test_sorgql_basic();
    print_test_summary("sorgql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
