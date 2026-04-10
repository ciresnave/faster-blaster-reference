/* Deterministic tests for sormlq_. */
#include "../test_common.h"
#include <stdio.h>

extern void sormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
                    const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork,
                    int *info);

static void test_sormlq_basic(void) {
    TEST_SUITE("sormlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int ldc = 2;
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormlq_ accepts zero tau");
        ASSERT_EQ_FLT(c[0], 1.0F, 1.0e-6F, "sormlq_ leaves c(0,0) unchanged when tau is zero");
        ASSERT_EQ_FLT(c[1], 3.0F, 1.0e-6F, "sormlq_ leaves c(1,0) unchanged when tau is zero");
        ASSERT_EQ_FLT(c[2], 2.0F, 1.0e-6F, "sormlq_ leaves c(0,1) unchanged when tau is zero");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "sormlq_ leaves c(1,1) unchanged when tau is zero");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float tau[1] = {2.0F};
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int ldc = 2;
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormlq_ applies a reflector from the left");
        ASSERT_EQ_FLT(c[0], -1.0F, 1.0e-6F, "sormlq_ flips c(0,0)");
        ASSERT_EQ_FLT(c[1], 3.0F, 1.0e-6F, "sormlq_ preserves c(1,0)");
        ASSERT_EQ_FLT(c[2], -2.0F, 1.0e-6F, "sormlq_ flips c(0,1)");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "sormlq_ preserves c(1,1)");
    }
}

int main(void) {
    srand(42);
    test_sormlq_basic();
    print_test_summary("sormlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
