/* Deterministic tests for sorglq_. */
#include "../test_common.h"
#include <stdio.h>

extern void sorglq_(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work,
                    const int *lwork, int *info);

static void test_sorglq_basic(void) {
    TEST_SUITE("sorglq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        float A[2] = {0.0F, 0.0F};
        int lda = 2;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sorglq_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "sorglq_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        float A[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        int lda = 2;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sorglq_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorglq_ accepts k=0");
        ASSERT_EQ_FLT(A[0], 1.0F, 1.0e-6F, "sorglq_ writes identity (0,0)");
        ASSERT_EQ_FLT(A[1], 0.0F, 1.0e-6F, "sorglq_ writes identity (1,0)");
        ASSERT_EQ_FLT(A[2], 0.0F, 1.0e-6F, "sorglq_ writes identity (0,1)");
        ASSERT_EQ_FLT(A[3], 1.0F, 1.0e-6F, "sorglq_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        float A[2] = {9.0F, 0.0F};
        int lda = 1;
        float tau[1] = {2.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sorglq_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorglq_ builds Q from a reflector");
        ASSERT_EQ_FLT(A[0], -1.0F, 1.0e-6F, "sorglq_ applies reflector to first entry");
        ASSERT_EQ_FLT(A[1], 0.0F, 1.0e-6F, "sorglq_ keeps orthogonal tail zero");
    }
}

int main(void) {
    srand(42);
    test_sorglq_basic();
    print_test_summary("sorglq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
