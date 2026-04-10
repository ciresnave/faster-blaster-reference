/* Test for zgebd2_ */
#include "../test_common.h"

extern void zgebd2_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                    double _Complex *taup, double _Complex *work, int *info);

#define REALPARTD(c) (((double *)&(c))[0])
#define IMAGPARTD(c) (((double *)&(c))[1])

static double _Complex make_complexd(double real, double imag) {
    double _Complex value = 0.0;
    REALPARTD(value) = real;
    IMAGPARTD(value) = imag;
    return value;
}

static void test_zgebd2_basic(void) {
    TEST_SUITE("zgebd2_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        double _Complex a[1] = {make_complexd(4.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {0.0};
        double _Complex taup[1] = {0.0};
        double _Complex work[1] = {0.0};
        int info = 0;
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-1, info, "zgebd2_: negative m");
    }

    TEST_CASE("rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double _Complex a[2] = {make_complexd(4.0, 0.0), make_complexd(0.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {0.0};
        double _Complex taup[1] = {0.0};
        double _Complex work[1] = {0.0};
        int info = 0;
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-4, info, "zgebd2_: invalid lda");
    }

    TEST_CASE("one by one copies diagonal");
    {
        int m = 1;
        int n = 1;
        double _Complex a[1] = {make_complexd(4.0, 0.0)};
        int lda = 1;
        double d[1] = {-1.0};
        double e[1] = {-2.0};
        double _Complex tauq[1] = {make_complexd(-3.0, 1.0)};
        double _Complex taup[1] = {make_complexd(-4.0, 1.0)};
        double _Complex work[1] = {0.0};
        int info = -1;
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "zgebd2_: one by one info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "zgebd2_: one by one diagonal");
        ASSERT_EQ_DBL(e[0], -2.0, 1.0e-12, "zgebd2_: one by one e unchanged");
        ASSERT_EQ_DBL(REALPARTD(tauq[0]), 0.0, 1.0e-12, "zgebd2_: one by one tauq real");
        ASSERT_EQ_DBL(IMAGPARTD(tauq[0]), 0.0, 1.0e-12, "zgebd2_: one by one tauq imag");
        ASSERT_EQ_DBL(REALPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_: one by one taup real");
        ASSERT_EQ_DBL(IMAGPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_: one by one taup imag");
    }

    TEST_CASE("already bidiagonal two by two stays bidiagonal");
    {
        int m = 2;
        int n = 2;
        double _Complex a[4] = {make_complexd(4.0, 0.0), make_complexd(0.0, 0.0), make_complexd(1.0, 0.0),
                                make_complexd(3.0, 0.0)};
        int lda = 2;
        double d[2] = {0.0, 0.0};
        double e[1] = {0.0};
        double _Complex tauq[2] = {make_complexd(-1.0, 0.0), make_complexd(-1.0, 0.0)};
        double _Complex taup[2] = {make_complexd(-1.0, 0.0), make_complexd(-1.0, 0.0)};
        double _Complex work[2] = {0.0, 0.0};
        int info = -1;
        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "zgebd2_: bidiagonal info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "zgebd2_: bidiagonal d0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "zgebd2_: bidiagonal d1");
        ASSERT_EQ_DBL(e[0], 1.0, 1.0e-12, "zgebd2_: bidiagonal e0");
        ASSERT_EQ_DBL(REALPARTD(tauq[0]), 0.0, 1.0e-12, "zgebd2_: bidiagonal tauq0 real");
        ASSERT_EQ_DBL(REALPARTD(taup[0]), 0.0, 1.0e-12, "zgebd2_: bidiagonal taup0 real");
    }

    TEST_CASE("n=0 quick return");
    {
        int m = 3, n = 0, lda = 3, info = -1;
        zgebd2_(&m, &n, NULL, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "zgebd2_: n=0 info");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1, n = -1, lda = 1, info = 0;
        double _Complex a[1] = {make_complexd(1.0, 0.0)};
        zgebd2_(&m, &n, a, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(-2, info, "zgebd2_: negative n");
    }
}

int main(void) {
    srand(42);
    test_zgebd2_basic();
    print_test_summary("zgebd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTD
#undef IMAGPARTD
