/* Deterministic tests for dgerq2_. */
#include "../test_common.h"

extern void dgerq2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);

static void test_dgerq2_basic(void) {
    TEST_SUITE("dgerq2_ basic");

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};

        dgerq2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -2, "dgerq2_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int info = 0;
        double a[2] = {0.0, 0.0};
        double tau[2] = {0.0, 0.0};

        dgerq2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -4, "dgerq2_ rejects lda < m");
    }

    TEST_CASE("Single row stores a deterministic reflector");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int info = -1;
        double a[2] = {1.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgerq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dgerq2_ accepts a simple 1x2 row");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "dgerq2_ stores reflector tail");
        ASSERT_EQ_DBL(a[1], -1.0, 1.0e-12, "dgerq2_ stores transformed diagonal");
        ASSERT_EQ_DBL(tau[0], 1.0, 1.0e-12, "dgerq2_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_dgerq2_basic();
    print_test_summary("dgerq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
