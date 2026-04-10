/* Deterministic tests for dormlq_. */
#include "../test_common.h"
#include <stdio.h>

extern void dormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *a,
                    const int *lda, const double *tau, double *c, const int *ldc, double *work, const int *lwork,
                    int *info);

static void test_dormlq_basic(void) {
    TEST_SUITE("dormlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double tau[1] = {0.0};
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        int ldc = 2;
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormlq_ accepts zero tau");
        ASSERT_EQ_DBL(c[0], 1.0, 1.0e-12, "dormlq_ leaves c(0,0) unchanged when tau is zero");
        ASSERT_EQ_DBL(c[1], 3.0, 1.0e-12, "dormlq_ leaves c(1,0) unchanged when tau is zero");
        ASSERT_EQ_DBL(c[2], 2.0, 1.0e-12, "dormlq_ leaves c(0,1) unchanged when tau is zero");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dormlq_ leaves c(1,1) unchanged when tau is zero");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double tau[1] = {2.0};
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        int ldc = 2;
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormlq_ applies a reflector from the left");
        ASSERT_EQ_DBL(c[0], -1.0, 1.0e-12, "dormlq_ flips c(0,0)");
        ASSERT_EQ_DBL(c[1], 3.0, 1.0e-12, "dormlq_ preserves c(1,0)");
        ASSERT_EQ_DBL(c[2], -2.0, 1.0e-12, "dormlq_ flips c(0,1)");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dormlq_ preserves c(1,1)");
    }
}

int main(void) {
    srand(42);
    test_dormlq_basic();
    print_test_summary("dormlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
