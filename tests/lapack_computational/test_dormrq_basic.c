/* Deterministic tests for dormrq_. */
#include "../test_common.h"

extern void dormrq_(char *, char *, int *, int *, int *, double *, int *, double *, double *, int *, double *, int *, int *);

static void test_dormrq_basic(void) {
    TEST_SUITE("dormrq_ basic");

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
        double a[2] = {0.0, 0.0};
        double tau[2] = {0.0, 0.0};
        double c[1] = {1.0};
        double work[1] = {0.0};

        dormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "dormrq_ rejects k > nq");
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
        double a[2] = {0.0, 0.0};
        double tau[1] = {0.0};
        double c[2] = {0.0, 0.0};
        double work[1] = {0.0};

        dormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormrq_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dormrq_ workspace query returns positive size");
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
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double c[2] = {2.0, 3.0};
        double work[1] = {0.0};

        dormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormrq_ accepts k=0");
        ASSERT_EQ_DBL(c[0], 2.0, 1.0e-12, "dormrq_ preserves first entry when k=0");
        ASSERT_EQ_DBL(c[1], 3.0, 1.0e-12, "dormrq_ preserves second entry when k=0");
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
        double a[2] = {1.0, -1.0};
        double tau[1] = {1.0};
        double c[2] = {2.0, 3.0};
        double work[1] = {0.0};

        dormrq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormrq_ applies one reflector");
        ASSERT_EQ_DBL(c[0], -3.0, 1.0e-12, "dormrq_ updates first entry");
        ASSERT_EQ_DBL(c[1], -2.0, 1.0e-12, "dormrq_ updates second entry");
    }
}

int main(void) {
    srand(42);
    test_dormrq_basic();
    print_test_summary("dormrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
