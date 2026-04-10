/* Deterministic tests for sorgrq_. */
#include "../test_common.h"

extern void sorgrq_(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work, const int *lwork, int *info);

static void test_sorgrq_basic(void) {
    TEST_SUITE("sorgrq_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "sorgrq_ rejects n < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgrq_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sorgrq_ workspace query returns positive size");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        float a[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgrq_ accepts k=0");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0e-6F, "sorgrq_ writes identity (0,0)");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "sorgrq_ writes identity (1,0)");
        ASSERT_EQ_FLT(a[2], 0.0F, 1.0e-6F, "sorgrq_ writes identity (0,1)");
        ASSERT_EQ_FLT(a[3], 1.0F, 1.0e-6F, "sorgrq_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector generates expected row");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float a[2] = {1.0F, -1.0F};
        float tau[1] = {1.0F};
        float work[1] = {0.0F};

        sorgrq_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorgrq_ builds Q from one reflector");
        ASSERT_EQ_FLT(a[0], -1.0F, 1.0e-6F, "sorgrq_ updates first entry");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "sorgrq_ zeroes final entry");
    }
}

int main(void) {
    srand(42);
    test_sorgrq_basic();
    print_test_summary("sorgrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
