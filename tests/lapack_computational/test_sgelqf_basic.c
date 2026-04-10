/* Deterministic tests for sgelqf_. */
#include "../test_common.h"
#include <stdio.h>

extern void sgelqf_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *lwork, int *info);

static void test_sgelqf_basic(void) {
    TEST_SUITE("sgelqf_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float A[2] = {1.0F, 2.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = -1;

        sgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "sgelqf_ reports invalid lda");
    }

    TEST_CASE("Quick return keeps info zero");
    {
        int m = 0;
        int n = 2;
        float A[1] = {7.0F};
        int lda = 1;
        float tau[1] = {3.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = -1;

        sgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgelqf_ quick return succeeds");
    }

    TEST_CASE("One row factorization stores reflector");
    {
        int m = 1;
        int n = 2;
        float A[2] = {3.0F, 4.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgelqf_ factors a single row");
        ASSERT_EQ_FLT(A[0], -5.0F, 1.0e-5F, "sgelqf_ stores beta on diagonal");
        ASSERT_EQ_FLT(A[1], 0.5F, 1.0e-5F, "sgelqf_ stores normalized reflector tail");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "sgelqf_ computes expected tau");
    }
}

int main(void) {
    srand(42);
    test_sgelqf_basic();
    print_test_summary("sgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
