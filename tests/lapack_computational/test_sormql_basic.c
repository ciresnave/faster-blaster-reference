/* Tests for sormql_ - single-precision apply Q from QL factorization */
#include "../test_common.h"
#include <math.h>

extern void sormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *A,
                    const int *lda, const float *tau, float *C, const int *ldc, float *work, const int *lwork,
                    int *info);

static void test_sormql_basic(void) {
    TEST_SUITE("sormql_ basic");

    TEST_CASE("m=0 quick return");
    {
        char side = 'L', trans = 'N';
        int m = 0, n = 0, k = 0, lda = 1, ldc = 1, lwork = 1, info = -1;
        float work[1];
        sormql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, NULL, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormql_: m=0 info");
    }

    TEST_CASE("k=0 leaves C unchanged");
    {
        char side = 'L', trans = 'N';
        int m = 2, n = 2, k = 0, lda = 2, ldc = 2, lwork = 64, info = -1;
        float C[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[64];
        sormql_(&side, &trans, &m, &n, &k, NULL, &lda, NULL, C, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormql_: k=0 info");
        ASSERT_EQ_FLT(C[0], 1.0F, 1.0e-6F, "sormql_: k=0 C(0,0) unchanged");
        ASSERT_EQ_FLT(C[3], 4.0F, 1.0e-6F, "sormql_: k=0 C(1,1) unchanged");
    }

    TEST_CASE("left no-trans with tau=0 leaves C unchanged");
    {
        char side = 'L', trans = 'N';
        int m = 2, n = 1, k = 1, lda = 2, ldc = 2, lwork = 64, info = -1;
        float A[2] = {0.0F, 1.0F};
        float tau[1] = {0.0F};
        float C[2] = {5.0F, 7.0F};
        float work[64];
        sormql_(&side, &trans, &m, &n, &k, A, &lda, tau, C, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormql_: tau=0 info");
        ASSERT_EQ_FLT(C[0], 5.0F, 1.0e-6F, "sormql_: tau=0 C(0) unchanged");
        ASSERT_EQ_FLT(C[1], 7.0F, 1.0e-6F, "sormql_: tau=0 C(1) unchanged");
    }

    TEST_CASE("right side with tau=0 leaves C unchanged");
    {
        char side = 'R', trans = 'N';
        int m = 1, n = 2, k = 1, lda = 2, ldc = 1, lwork = 64, info = -1;
        float A[2] = {0.0F, 1.0F};
        float tau[1] = {0.0F};
        float C[2] = {3.0F, 9.0F};
        float work[64];
        sormql_(&side, &trans, &m, &n, &k, A, &lda, tau, C, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormql_: right tau=0 info");
        ASSERT_EQ_FLT(C[0], 3.0F, 1.0e-6F, "sormql_: right tau=0 C(0)");
        ASSERT_EQ_FLT(C[1], 9.0F, 1.0e-6F, "sormql_: right tau=0 C(1)");
    }
}

int main(void) {
    srand(42);
    test_sormql_basic();
    print_test_summary("sormql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
