/* Deterministic tests for dgelq2_. */
#include "../test_common.h"

extern void dgelq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);

static void test_dgelq2_basic(void) {
    TEST_SUITE("dgelq2_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double a[2] = {1.0, 2.0};
        int lda = 1;
        double tau[1] = {0.0};
        double work[1] = {0.0};
        int info = -1;

        dgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -4, "dgelq2_ reports invalid lda");
    }

    TEST_CASE("Quick return keeps info zero");
    {
        int m = 0;
        int n = 2;
        double a[1] = {7.0};
        int lda = 1;
        double tau[1] = {3.0};
        double work[1] = {0.0};
        int info = -1;

        dgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dgelq2_ quick return succeeds");
    }

    TEST_CASE("One row factorization stores reflector");
    {
        int m = 1;
        int n = 2;
        double a[2] = {3.0, 4.0};
        int lda = 1;
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int info = -1;

        dgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dgelq2_ factors a single row");
        ASSERT_EQ_DBL(a[0], -5.0, 1.0e-12, "dgelq2_ stores beta on diagonal");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0e-12, "dgelq2_ stores normalized reflector tail");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dgelq2_ computes expected tau");
    }
}

int main(void) {
    srand(42);
    test_dgelq2_basic();
    print_test_summary("dgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
