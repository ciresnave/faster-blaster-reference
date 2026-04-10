/* Deterministic tests for sorgr2_. */
#include "../test_common.h"

extern void sorgr2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);

static void test_sorgr2_basic(void) {
    TEST_SUITE("sorgr2_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        int lda = 2;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sorgr2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "sorgr2_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        int lda = 2;
        int info = -1;
        float a[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sorgr2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sorgr2_ accepts k=0");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0e-6F, "sorgr2_ writes identity (0,0)");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "sorgr2_ writes identity (1,0)");
        ASSERT_EQ_FLT(a[2], 0.0F, 1.0e-6F, "sorgr2_ writes identity (0,1)");
        ASSERT_EQ_FLT(a[3], 1.0F, 1.0e-6F, "sorgr2_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector generates expected row");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int info = -1;
        float a[2] = {1.0F, -1.0F};
        float tau[1] = {1.0F};
        float work[1] = {0.0F};

        sorgr2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sorgr2_ builds Q from one reflector");
        ASSERT_EQ_FLT(a[0], -1.0F, 1.0e-6F, "sorgr2_ updates first entry");
        ASSERT_EQ_FLT(a[1], 0.0F, 1.0e-6F, "sorgr2_ zeroes final entry");
    }
}

int main(void) {
    srand(42);
    test_sorgr2_basic();
    print_test_summary("sorgr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
