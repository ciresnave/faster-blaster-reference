/* Test for zlabrd_ */
#include "../test_common.h"

extern void zlabrd_(int *m, int *n, int *nb, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                    double _Complex *taup, double _Complex *x, int *ldx, double _Complex *y, int *ldy);

#define REALPARTD(c) (((double *)&(c))[0])
#define IMAGPARTD(c) (((double *)&(c))[1])

static double _Complex make_complexd(double real, double imag) {
    double _Complex value = 0.0;
    REALPARTD(value) = real;
    IMAGPARTD(value) = imag;
    return value;
}

static void test_zlabrd_basic(void) {
    TEST_SUITE("zlabrd_ basic");

    TEST_CASE("zero dimensions leave outputs unchanged");
    {
        int m = 0;
        int n = 2;
        int nb = 1;
        double _Complex a[1] = {make_complexd(5.0, 0.0)};
        int lda = 1;
        double d[1] = {-1.0};
        double e[1] = {-2.0};
        double _Complex tauq[1] = {make_complexd(-3.0, 1.0)};
        double _Complex taup[1] = {make_complexd(-4.0, 1.0)};
        double _Complex x[1] = {make_complexd(7.0, 1.0)};
        int ldx = 1;
        double _Complex y[1] = {make_complexd(8.0, 1.0)};
        int ldy = 1;
        zlabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_DBL(d[0], -1.0, 1.0e-12, "zlabrd_: zero dims d unchanged");
        ASSERT_EQ_DBL(REALPARTD(tauq[0]), -3.0, 1.0e-12, "zlabrd_: zero dims tauq unchanged");
        ASSERT_EQ_DBL(REALPARTD(x[0]), 7.0, 1.0e-12, "zlabrd_: zero dims x unchanged");
    }

    TEST_CASE("one by one copies diagonal and zeroes taus");
    {
        int m = 1;
        int n = 1;
        int nb = 1;
        double _Complex a[1] = {make_complexd(4.0, 0.0)};
        int lda = 1;
        double d[1] = {-1.0};
        double e[1] = {-2.0};
        double _Complex tauq[1] = {make_complexd(-3.0, 1.0)};
        double _Complex taup[1] = {make_complexd(-4.0, 1.0)};
        double _Complex x[1] = {make_complexd(7.0, 1.0)};
        int ldx = 1;
        double _Complex y[1] = {make_complexd(8.0, 1.0)};
        int ldy = 1;
        zlabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "zlabrd_: one by one d");
        ASSERT_EQ_DBL(REALPARTD(tauq[0]), 0.0, 1.0e-12, "zlabrd_: one by one tauq real");
        ASSERT_EQ_DBL(REALPARTD(taup[0]), 0.0, 1.0e-12, "zlabrd_: one by one taup real");
        ASSERT_EQ_DBL(REALPARTD(x[0]), 7.0, 1.0e-12, "zlabrd_: one by one x unchanged");
        ASSERT_EQ_DBL(REALPARTD(y[0]), 8.0, 1.0e-12, "zlabrd_: one by one y unchanged");
    }

    TEST_CASE("two by two single step yields zero x tail when taup is zero");
    {
        int m = 2;
        int n = 2;
        int nb = 1;
        double _Complex a[4] = {make_complexd(4.0, 0.0), make_complexd(3.0, 0.0), make_complexd(2.0, 0.0),
                                make_complexd(5.0, 0.0)};
        int lda = 2;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {0.0};
        double _Complex taup[1] = {make_complexd(1.0, 0.0)};
        double _Complex x[2] = {make_complexd(9.0, 0.0), make_complexd(9.0, 0.0)};
        int ldx = 2;
        double _Complex y[2] = {make_complexd(7.0, 0.0), make_complexd(7.0, 0.0)};
        int ldy = 2;
        zlabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_DBL(REALPARTD(taup[0]), 0.0, 1.0e-12, "zlabrd_: taup zero for n=2 real");
        ASSERT_EQ_DBL(IMAGPARTD(taup[0]), 0.0, 1.0e-12, "zlabrd_: taup zero for n=2 imag");
        ASSERT_EQ_DBL(REALPARTD(x[1]), 0.0, 1.0e-12, "zlabrd_: x tail zero real");
        ASSERT_EQ_DBL(IMAGPARTD(x[1]), 0.0, 1.0e-12, "zlabrd_: x tail zero imag");
    }
}

int main(void) {
    srand(42);
    test_zlabrd_basic();
    print_test_summary("zlabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTD
#undef IMAGPARTD
