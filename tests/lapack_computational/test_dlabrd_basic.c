/* Test for dlabrd_ */
#include "../test_common.h"

extern void dlabrd_(int *m, int *n, int *nb, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                    double *x, int *ldx, double *y, int *ldy);

static void test_dlabrd_basic(void) {
    TEST_SUITE("dlabrd_ basic");

    TEST_CASE("zero dimensions leave outputs unchanged");
    {
        int m = 0;
        int n = 2;
        int nb = 1;
        double a[1] = {5.0};
        int lda = 1;
        double d[1] = {-1.0};
        double e[1] = {-2.0};
        double tauq[1] = {-3.0};
        double taup[1] = {-4.0};
        double x[1] = {7.0};
        int ldx = 1;
        double y[1] = {8.0};
        int ldy = 1;
        dlabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_DBL(d[0], -1.0, 1.0e-12, "dlabrd_: zero dims d unchanged");
        ASSERT_EQ_DBL(tauq[0], -3.0, 1.0e-12, "dlabrd_: zero dims tauq unchanged");
        ASSERT_EQ_DBL(x[0], 7.0, 1.0e-12, "dlabrd_: zero dims x unchanged");
    }

    TEST_CASE("one by one copies diagonal and zeroes taus");
    {
        int m = 1;
        int n = 1;
        int nb = 1;
        double a[1] = {4.0};
        int lda = 1;
        double d[1] = {-1.0};
        double e[1] = {-2.0};
        double tauq[1] = {-3.0};
        double taup[1] = {-4.0};
        double x[1] = {7.0};
        int ldx = 1;
        double y[1] = {8.0};
        int ldy = 1;
        dlabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "dlabrd_: one by one d");
        ASSERT_EQ_DBL(tauq[0], 0.0, 1.0e-12, "dlabrd_: one by one tauq");
        ASSERT_EQ_DBL(taup[0], 0.0, 1.0e-12, "dlabrd_: one by one taup");
        ASSERT_EQ_DBL(x[0], 7.0, 1.0e-12, "dlabrd_: one by one x unchanged");
        ASSERT_EQ_DBL(y[0], 8.0, 1.0e-12, "dlabrd_: one by one y unchanged");
    }

    TEST_CASE("two by two single step yields zero x tail when taup is zero");
    {
        int m = 2;
        int n = 2;
        int nb = 1;
        double a[4] = {4.0, 3.0, 2.0, 5.0};
        int lda = 2;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {1.0};
        double x[2] = {9.0, 9.0};
        int ldx = 2;
        double y[2] = {7.0, 7.0};
        int ldy = 2;
        dlabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_DBL(taup[0], 0.0, 1.0e-12, "dlabrd_: taup zero for n=2");
        ASSERT_EQ_DBL(x[1], 0.0, 1.0e-12, "dlabrd_: x tail zero when taup zero");
    }
}

int main(void) {
    srand(42);
    test_dlabrd_basic();
    print_test_summary("dlabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
