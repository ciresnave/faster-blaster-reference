/* Tests for dorgql_ - double-precision generate Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void dorgql_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau,
                    double *work, const int *lwork, int *info);

static void test_dorgql_basic(void) {
    TEST_SUITE("dorgql_ basic");

    TEST_CASE("m=0 quick return");
    {
        int m = 0, n = 0, k = 0, lda = 1, lwork = 1, info = -1;
        double work[1];
        dorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgql_: m=0 info");
    }

    TEST_CASE("k=0 generates identity");
    {
        int m = 3, n = 3, k = 0, lda = 3, lwork = 64, info = -1;
        double A[9] = {0};
        double work[64];
        dorgql_(&m, &n, &k, A, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgql_: k=0 info");
        ASSERT_EQ_DBL(A[0], 1.0, 1.0e-12, "dorgql_: k=0 A(0,0)=1");
        ASSERT_EQ_DBL(A[4], 1.0, 1.0e-12, "dorgql_: k=0 A(1,1)=1");
        ASSERT_EQ_DBL(A[8], 1.0, 1.0e-12, "dorgql_: k=0 A(2,2)=1");
        ASSERT_EQ_DBL(A[1], 0.0, 1.0e-12, "dorgql_: k=0 A(1,0)=0");
    }

    TEST_CASE("invalid m returns info=-1");
    {
        int m = -1, n = 0, k = 0, lda = 1, lwork = 1, info = 0;
        double work[1];
        dorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dorgql_: negative m info");
    }

    TEST_CASE("n > m returns info=-2");
    {
        int m = 2, n = 3, k = 0, lda = 2, lwork = 1, info = 0;
        double work[1];
        dorgql_(&m, &n, &k, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dorgql_: n>m info");
    }
}

int main(void) {
    srand(42);
    test_dorgql_basic();
    print_test_summary("dorgql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
