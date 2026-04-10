/* Deterministic tests for dorglq_. */
#include "../test_common.h"
#include <stdio.h>

extern void dorglq_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau,
                    double *work, const int *lwork, int *info);

static void test_dorglq_basic(void) {
    TEST_SUITE("dorglq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        double A[2] = {0.0, 0.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dorglq_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dorglq_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        double A[4] = {5.0, 6.0, 7.0, 8.0};
        int lda = 2;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dorglq_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorglq_ accepts k=0");
        ASSERT_EQ_DBL(A[0], 1.0, 1.0e-12, "dorglq_ writes identity (0,0)");
        ASSERT_EQ_DBL(A[1], 0.0, 1.0e-12, "dorglq_ writes identity (1,0)");
        ASSERT_EQ_DBL(A[2], 0.0, 1.0e-12, "dorglq_ writes identity (0,1)");
        ASSERT_EQ_DBL(A[3], 1.0, 1.0e-12, "dorglq_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        double A[2] = {9.0, 0.0};
        int lda = 1;
        double tau[1] = {2.0};
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dorglq_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorglq_ builds Q from a reflector");
        ASSERT_EQ_DBL(A[0], -1.0, 1.0e-12, "dorglq_ applies reflector to first entry");
        ASSERT_EQ_DBL(A[1], 0.0, 1.0e-12, "dorglq_ keeps orthogonal tail zero");
    }
}

int main(void) {
    srand(42);
    test_dorglq_basic();
    print_test_summary("dorglq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
