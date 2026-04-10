/* Deterministic tests for dgelqf_. */
#include "../test_common.h"
#include <stdio.h>

extern void dgelqf_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *lwork, int *info);

static void test_dgelqf_basic(void) {
    TEST_SUITE("dgelqf_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double A[2] = {1.0, 2.0};
        int lda = 1;
        double tau[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = -1;

        dgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "dgelqf_ reports invalid lda");
    }

    TEST_CASE("Quick return keeps info zero");
    {
        int m = 0;
        int n = 2;
        double A[1] = {7.0};
        int lda = 1;
        double tau[1] = {3.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = -1;

        dgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgelqf_ quick return succeeds");
    }

    TEST_CASE("One row factorization stores reflector");
    {
        int m = 1;
        int n = 2;
        double A[2] = {3.0, 4.0};
        int lda = 1;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgelqf_ factors a single row");
        ASSERT_EQ_DBL(A[0], -5.0, 1.0e-12, "dgelqf_ stores beta on diagonal");
        ASSERT_EQ_DBL(A[1], 0.5, 1.0e-12, "dgelqf_ stores normalized reflector tail");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dgelqf_ computes expected tau");
    }
}

int main(void) {
    srand(42);
    test_dgelqf_basic();
    print_test_summary("dgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
