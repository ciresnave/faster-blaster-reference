/* Deterministic tests for sgelq2_. */
#include "../test_common.h"

extern void sgelq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);

static void test_sgelq2_basic(void) {
    TEST_SUITE("sgelq2_ basic");

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float a[2] = {1.0F, 2.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float work[1] = {0.0F};
        int info = -1;

        sgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -4, "sgelq2_ reports invalid lda");
    }

    TEST_CASE("Quick return keeps info zero");
    {
        int m = 0;
        int n = 2;
        float a[1] = {7.0F};
        int lda = 1;
        float tau[1] = {3.0F};
        float work[1] = {0.0F};
        int info = -1;

        sgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sgelq2_ quick return succeeds");
    }

    TEST_CASE("One row factorization stores reflector");
    {
        int m = 1;
        int n = 2;
        float a[2] = {3.0F, 4.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        sgelq2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "sgelq2_ factors a single row");
        ASSERT_EQ_FLT(a[0], -5.0F, 1.0e-5F, "sgelq2_ stores beta on diagonal");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0e-5F, "sgelq2_ stores normalized reflector tail");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "sgelq2_ computes expected tau");
    }
}

int main(void) {
    srand(42);
    test_sgelq2_basic();
    print_test_summary("sgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
