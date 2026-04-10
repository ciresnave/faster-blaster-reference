/* Deterministic tests for dgerqf_. */
#include "../test_common.h"

extern void dgerqf_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *lwork, int *info);

static void test_dgerqf_basic(void) {
    TEST_SUITE("dgerqf_ basic");

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dgerqf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[2] = {0.0, 0.0};
        double tau[2] = {0.0, 0.0};
        double work[1] = {0.0};

        dgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "dgerqf_ rejects lda < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgerqf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dgerqf_ workspace query returns positive size");
    }

    TEST_CASE("Single row stores deterministic reflector");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double a[2] = {1.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgerqf_ accepts a simple 1x2 row");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "dgerqf_ stores reflector tail");
        ASSERT_EQ_DBL(a[1], -1.0, 1.0e-12, "dgerqf_ stores transformed diagonal");
        ASSERT_EQ_DBL(tau[0], 1.0, 1.0e-12, "dgerqf_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_dgerqf_basic();
    print_test_summary("dgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
