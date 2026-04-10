/* Test for slabrd_ */
#include "../test_common.h"

extern void slabrd_(int *m, int *n, int *nb, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *x,
                    int *ldx, float *y, int *ldy);

static void test_slabrd_basic(void) {
    TEST_SUITE("slabrd_ basic");

    TEST_CASE("zero dimensions leave outputs unchanged");
    {
        int m = 0;
        int n = 2;
        int nb = 1;
        float a[1] = {5.0F};
        int lda = 1;
        float d[1] = {-1.0F};
        float e[1] = {-2.0F};
        float tauq[1] = {-3.0F};
        float taup[1] = {-4.0F};
        float x[1] = {7.0F};
        int ldx = 1;
        float y[1] = {8.0F};
        int ldy = 1;
        slabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_FLT(d[0], -1.0F, 1.0e-6F, "slabrd_: zero dims d unchanged");
        ASSERT_EQ_FLT(tauq[0], -3.0F, 1.0e-6F, "slabrd_: zero dims tauq unchanged");
        ASSERT_EQ_FLT(x[0], 7.0F, 1.0e-6F, "slabrd_: zero dims x unchanged");
    }

    TEST_CASE("one by one copies diagonal and zeroes taus");
    {
        int m = 1;
        int n = 1;
        int nb = 1;
        float a[1] = {4.0F};
        int lda = 1;
        float d[1] = {-1.0F};
        float e[1] = {-2.0F};
        float tauq[1] = {-3.0F};
        float taup[1] = {-4.0F};
        float x[1] = {7.0F};
        int ldx = 1;
        float y[1] = {8.0F};
        int ldy = 1;
        slabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "slabrd_: one by one d");
        ASSERT_EQ_FLT(tauq[0], 0.0F, 1.0e-6F, "slabrd_: one by one tauq");
        ASSERT_EQ_FLT(taup[0], 0.0F, 1.0e-6F, "slabrd_: one by one taup");
        ASSERT_EQ_FLT(x[0], 7.0F, 1.0e-6F, "slabrd_: one by one x unchanged");
        ASSERT_EQ_FLT(y[0], 8.0F, 1.0e-6F, "slabrd_: one by one y unchanged");
    }

    TEST_CASE("two by two single step yields zero x tail when taup is zero");
    {
        int m = 2;
        int n = 2;
        int nb = 1;
        float a[4] = {4.0F, 3.0F, 2.0F, 5.0F};
        int lda = 2;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {1.0F};
        float x[2] = {9.0F, 9.0F};
        int ldx = 2;
        float y[2] = {7.0F, 7.0F};
        int ldy = 2;
        slabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_FLT(taup[0], 0.0F, 1.0e-6F, "slabrd_: taup zero for n=2");
        ASSERT_EQ_FLT(x[1], 0.0F, 1.0e-6F, "slabrd_: x tail zero when taup zero");
    }
}

int main(void) {
    srand(42);
    test_slabrd_basic();
    print_test_summary("slabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
