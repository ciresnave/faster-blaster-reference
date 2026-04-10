/* Deterministic tests for dorgrq_. */
#include "../test_common.h"

extern void dorgrq_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau, double *work, const int *lwork, int *info);

static void test_dorgrq_basic(void) {
    TEST_SUITE("dorgrq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dorgrq_ rejects n < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgrq_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dorgrq_ workspace query returns positive size");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        double a[4] = {5.0, 6.0, 7.0, 8.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgrq_ accepts k=0");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "dorgrq_ writes identity (0,0)");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "dorgrq_ writes identity (1,0)");
        ASSERT_EQ_DBL(a[2], 0.0, 1.0e-12, "dorgrq_ writes identity (0,1)");
        ASSERT_EQ_DBL(a[3], 1.0, 1.0e-12, "dorgrq_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector generates expected row");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double a[2] = {1.0, -1.0};
        double tau[1] = {1.0};
        double work[1] = {0.0};

        dorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorgrq_ builds Q from one reflector");
        ASSERT_EQ_DBL(a[0], -1.0, 1.0e-12, "dorgrq_ updates first entry");
        ASSERT_EQ_DBL(a[1], 0.0, 1.0e-12, "dorgrq_ zeroes final entry");
    }
}

int main(void) {
    srand(42);
    test_dorgrq_basic();
    print_test_summary("dorgrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
