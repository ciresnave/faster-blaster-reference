/* Deterministic tests for sgerq2_. */
#include "../test_common.h"

extern void sgerq2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);

static void test_sgerq2_basic(void) {
    TEST_SUITE("sgerq2_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int info = 0;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};

        sgerq2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -1, "sgerq2_ rejects negative m");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};

        sgerq2_(&m, &n, a, &lda, tau, NULL, &info);
        ASSERT_EQ_INT(info, -4, "sgerq2_ rejects lda < m");
    }

    TEST_CASE("Single row stores a deterministic reflector");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int info = -1;
        float a[2] = {1.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgerq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sgerq2_ accepts a simple 1x2 row");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0e-6F, "sgerq2_ stores reflector tail");
        ASSERT_EQ_FLT(a[1], -1.0F, 1.0e-6F, "sgerq2_ stores transformed diagonal");
        ASSERT_EQ_FLT(tau[0], 1.0F, 1.0e-6F, "sgerq2_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_sgerq2_basic();
    print_test_summary("sgerq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
