/* Deterministic tests for sormrq_. */
#include "../test_common.h"

extern void sormrq_(char *, char *, int *, int *, int *, float *, int *, float *, float *, int *, float *, int *, int *);

static void test_sormrq_basic(void) {
    TEST_SUITE("sormrq_ basic");

    TEST_CASE("Rejects k larger than order");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 2;
        int lda = 2;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float tau[2] = {0.0F, 0.0F};
        float c[1] = {1.0F};
        float work[1] = {0.0F};

        sormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "sormrq_ rejects k > nq");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = -1;
        int info = -1;
        float a[2] = {0.0F, 0.0F};
        float tau[1] = {0.0F};
        float c[2] = {0.0F, 0.0F};
        float work[1] = {0.0F};

        sormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormrq_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sormrq_ workspace query returns positive size");
    }

    TEST_CASE("k zero leaves matrix unchanged");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float c[2] = {2.0F, 3.0F};
        float work[1] = {0.0F};

        sormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormrq_ accepts k=0");
        ASSERT_EQ_FLT(c[0], 2.0F, 1.0e-6F, "sormrq_ preserves first entry when k=0");
        ASSERT_EQ_FLT(c[1], 3.0F, 1.0e-6F, "sormrq_ preserves second entry when k=0");
    }

    TEST_CASE("Single reflector updates a row from the right");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float a[2] = {1.0F, -1.0F};
        float tau[1] = {1.0F};
        float c[2] = {2.0F, 3.0F};
        float work[1] = {0.0F};

        sormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormrq_ applies one reflector");
        ASSERT_EQ_FLT(c[0], -3.0F, 1.0e-6F, "sormrq_ updates first entry");
        ASSERT_EQ_FLT(c[1], -2.0F, 1.0e-6F, "sormrq_ updates second entry");
    }
}

int main(void) {
    srand(42);
    test_sormrq_basic();
    print_test_summary("sormrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
