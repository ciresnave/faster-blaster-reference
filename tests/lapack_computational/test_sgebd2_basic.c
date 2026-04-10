/* Test for sgebd2_ */
#include "../test_common.h"
#include <math.h>

extern void sgebd2_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *work,
                    int *info);

static void test_sgebd2_basic(void) {
    TEST_SUITE("sgebd2_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        float a[1] = {4.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};
        int info = 0;
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-1, info, "sgebd2_: negative m");
    }

    TEST_CASE("rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float a[2] = {4.0F, 0.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};
        int info = 0;
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-4, info, "sgebd2_: invalid lda");
    }

    TEST_CASE("one by one copies diagonal");
    {
        int m = 1;
        int n = 1;
        float a[1] = {4.0F};
        int lda = 1;
        float d[1] = {-1.0F};
        float e[1] = {-2.0F};
        float tauq[1] = {-3.0F};
        float taup[1] = {-4.0F};
        float work[1] = {0.0F};
        int info = -1;
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "sgebd2_: one by one info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "sgebd2_: one by one diagonal");
        ASSERT_EQ_FLT(e[0], -2.0F, 1.0e-6F, "sgebd2_: one by one e unchanged");
        ASSERT_EQ_FLT(tauq[0], 0.0F, 1.0e-6F, "sgebd2_: one by one tauq");
        ASSERT_EQ_FLT(taup[0], 0.0F, 1.0e-6F, "sgebd2_: one by one taup");
    }

    TEST_CASE("already bidiagonal two by two stays bidiagonal");
    {
        int m = 2;
        int n = 2;
        float a[4] = {4.0F, 0.0F, 1.0F, 3.0F};
        int lda = 2;
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float tauq[2] = {-1.0F, -1.0F};
        float taup[2] = {-1.0F, -1.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "sgebd2_: bidiagonal info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "sgebd2_: bidiagonal d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-6F, "sgebd2_: bidiagonal d1");
        ASSERT_EQ_FLT(e[0], 1.0F, 1.0e-6F, "sgebd2_: bidiagonal e0");
        ASSERT_EQ_FLT(tauq[0], 0.0F, 1.0e-6F, "sgebd2_: bidiagonal tauq0");
        ASSERT_EQ_FLT(taup[0], 0.0F, 1.0e-6F, "sgebd2_: bidiagonal taup0");
    }

    TEST_CASE("n=0 quick return");
    {
        int m = 3, n = 0, lda = 3, info = -1;
        sgebd2_(&m, &n, NULL, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "sgebd2_: n=0 info");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1, n = -1, lda = 1, info = 0;
        float a[1] = {1.0F};
        sgebd2_(&m, &n, a, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(-2, info, "sgebd2_: negative n");
    }

    TEST_CASE("3x2 tall matrix produces valid bidiagonal");
    {
        int m = 3, n = 2, lda = 3;
        /* A = [1 2; 3 4; 5 6] in column-major */
        float a[6] = {1.0F, 3.0F, 5.0F, 2.0F, 4.0F, 6.0F};
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float tauq[2] = {0.0F, 0.0F};
        float taup[2] = {0.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;
        sgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "sgebd2_: 3x2 info");
        /* d should be non-trivial (nonzero diagonal entries) */
        ASSERT_TRUE(fabsf(d[0]) > 1.0e-6F, "sgebd2_: 3x2 d[0] nonzero");
        ASSERT_TRUE(fabsf(d[1]) > 1.0e-6F, "sgebd2_: 3x2 d[1] nonzero");
    }
}

int main(void) {
    srand(42);
    test_sgebd2_basic();
    print_test_summary("sgebd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
