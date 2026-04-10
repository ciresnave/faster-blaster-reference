/* Test for dgebd2_ */
#include "../test_common.h"
#include <math.h>

extern void dgebd2_(int *m, int *n, double *a, int *lda, double *d, double *e, double *tauq, double *taup, double *work,
                    int *info);

static void test_dgebd2_basic(void) {
    TEST_SUITE("dgebd2_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        double a[1] = {4.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};
        int info = 0;
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-1, info, "dgebd2_: negative m");
    }

    TEST_CASE("rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double a[2] = {4.0, 0.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};
        int info = 0;
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-4, info, "dgebd2_: invalid lda");
    }

    TEST_CASE("one by one copies diagonal");
    {
        int m = 1;
        int n = 1;
        double a[1] = {4.0};
        int lda = 1;
        double d[1] = {-1.0};
        double e[1] = {-2.0};
        double tauq[1] = {-3.0};
        double taup[1] = {-4.0};
        double work[1] = {0.0};
        int info = -1;
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "dgebd2_: one by one info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "dgebd2_: one by one diagonal");
        ASSERT_EQ_DBL(e[0], -2.0, 1.0e-12, "dgebd2_: one by one e unchanged");
        ASSERT_EQ_DBL(tauq[0], 0.0, 1.0e-12, "dgebd2_: one by one tauq");
        ASSERT_EQ_DBL(taup[0], 0.0, 1.0e-12, "dgebd2_: one by one taup");
    }

    TEST_CASE("already bidiagonal two by two stays bidiagonal");
    {
        int m = 2;
        int n = 2;
        double a[4] = {4.0, 0.0, 1.0, 3.0};
        int lda = 2;
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double tauq[2] = {-1.0, -1.0};
        double taup[2] = {-1.0, -1.0};
        double work[2] = {0.0, 0.0};
        int info = -1;
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "dgebd2_: bidiagonal info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "dgebd2_: bidiagonal d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "dgebd2_: bidiagonal d1");
        ASSERT_EQ_DBL(e[0], 1.0, 1.0e-12, "dgebd2_: bidiagonal e0");
        ASSERT_EQ_DBL(tauq[0], 0.0, 1.0e-12, "dgebd2_: bidiagonal tauq0");
        ASSERT_EQ_DBL(taup[0], 0.0, 1.0e-12, "dgebd2_: bidiagonal taup0");
    }

    TEST_CASE("n=0 quick return");
    {
        int m = 3, n = 0, lda = 3, info = -1;
        dgebd2_(&m, &n, NULL, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "dgebd2_: n=0 info");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1, n = -1, lda = 1, info = 0;
        double a[1] = {1.0};
        dgebd2_(&m, &n, a, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(-2, info, "dgebd2_: negative n");
    }

    TEST_CASE("3x2 tall matrix produces valid bidiagonal");
    {
        int m = 3, n = 2, lda = 3;
        double a[6] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double tauq[2] = {0.0, 0.0};
        double taup[2] = {0.0, 0.0};
        double work[2] = {0.0, 0.0};
        int info = -1;
        dgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "dgebd2_: 3x2 info");
        ASSERT_TRUE(fabs(d[0]) > 1.0e-12, "dgebd2_: 3x2 d[0] nonzero");
        ASSERT_TRUE(fabs(d[1]) > 1.0e-12, "dgebd2_: 3x2 d[1] nonzero");
    }
}

int main(void) {
    srand(42);
    test_dgebd2_basic();
    print_test_summary("dgebd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
