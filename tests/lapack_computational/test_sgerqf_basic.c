/* Deterministic tests for sgerqf_. */
#include "../test_common.h"

extern void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

static void test_sgerqf_basic(void) {
    TEST_SUITE("sgerqf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sgerqf_ rejects negative m");
    }

    TEST_CASE("Rejects lda smaller than m");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};
        float work[1] = {0.0F};

        sgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "sgerqf_ rejects lda < m");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int info = -1;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgerqf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sgerqf_ workspace query returns positive size");
    }

    TEST_CASE("Single row stores deterministic reflector");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float a[2] = {1.0F, 0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgerqf_ accepts a simple 1x2 row");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0e-6F, "sgerqf_ stores reflector tail");
        ASSERT_EQ_FLT(a[1], -1.0F, 1.0e-6F, "sgerqf_ stores transformed diagonal");
        ASSERT_EQ_FLT(tau[0], 1.0F, 1.0e-6F, "sgerqf_ returns reflector scalar");
    }
}

int main(void) {
    srand(42);
    test_sgerqf_basic();
    print_test_summary("sgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
