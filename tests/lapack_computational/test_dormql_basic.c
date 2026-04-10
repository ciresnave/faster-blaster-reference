/* Tests for dormql_ - double-precision apply Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void dormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *A,
                    const int *lda, const double *tau, double *C, const int *ldc, double *work, const int *lwork,
                    int *info);

static void test_dormql_basic(void) {
    TEST_SUITE("dormql_ basic");

    TEST_CASE("m=0 quick return");
    {
        char side = 'L', trans = 'N';
        int m = 0, n = 0, k = 0, lda = 1, ldc = 1, lwork = 1, info = -1;
        double work[1];
        dormql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, NULL, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormql_: m=0 info");
    }

    TEST_CASE("k=0 leaves C unchanged");
    {
        char side = 'L', trans = 'N';
        int m = 2, n = 2, k = 0, lda = 2, ldc = 2, lwork = 64, info = -1;
        double C[4] = {1.0, 2.0, 3.0, 4.0};
        double work[64];
        dormql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, C, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormql_: k=0 info");
        ASSERT_EQ_DBL(C[0], 1.0, 1.0e-12, "dormql_: k=0 C(0,0) unchanged");
        ASSERT_EQ_DBL(C[3], 4.0, 1.0e-12, "dormql_: k=0 C(1,1) unchanged");
    }

    TEST_CASE("left no-trans with tau=0 leaves C unchanged");
    {
        char side = 'L', trans = 'N';
        int m = 2, n = 1, k = 1, lda = 2, ldc = 2, lwork = 64, info = -1;
        double A[2] = {0.0, 1.0};
        double tau[1] = {0.0};
        double C[2] = {5.0, 7.0};
        double work[64];
        dormql_(&side, &trans, &m, &n, &k, A, &lda, tau, C, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormql_: tau=0 info");
        ASSERT_EQ_DBL(C[0], 5.0, 1.0e-12, "dormql_: tau=0 C(0) unchanged");
        ASSERT_EQ_DBL(C[1], 7.0, 1.0e-12, "dormql_: tau=0 C(1) unchanged");
    }

    TEST_CASE("right side with tau=0 leaves C unchanged");
    {
        char side = 'R', trans = 'N';
        int m = 1, n = 2, k = 1, lda = 2, ldc = 1, lwork = 64, info = -1;
        double A[2] = {0.0, 1.0};
        double tau[1] = {0.0};
        double C[2] = {3.0, 9.0};
        double work[64];
        dormql_(&side, &trans, &m, &n, &k, A, &lda, tau, C, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormql_: right tau=0 info");
        ASSERT_EQ_DBL(C[0], 3.0, 1.0e-12, "dormql_: right tau=0 C(0)");
        ASSERT_EQ_DBL(C[1], 9.0, 1.0e-12, "dormql_: right tau=0 C(1)");
    }
}

int main(void) {
    srand(42);
    test_dormql_basic();
    print_test_summary("dormql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
