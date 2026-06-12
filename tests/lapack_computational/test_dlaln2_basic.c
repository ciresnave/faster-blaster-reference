/* Test for dlaln2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaln2_(int *ltrans, int *na, int *nw, double *smin, double *ca, double *a, int *lda, double *d1,
                    double *d2, double *b, int *ldb, double *wr, double *wi, double *x, int *ldx, double *scale,
                    double *xnorm, int *info);

static void test_dlaln2_basic(void) {
    TEST_SUITE("dlaln2_ basic");

    TEST_CASE("Complex 1x1 system solve");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 2;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[1] = {2.0};
        double d1 = 1.0;
        double d2 = 0.0;
        double b[2] = {3.0, 0.0};
        double wr = 1.0;
        double wi = 1.0;
        double x[2] = {0.0, 0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "dlaln2 info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "scale");
        ASSERT_EQ_DBL(x[0], 1.5, 1.0e-12, "solution real");
        ASSERT_EQ_DBL(x[1], 1.5, 1.0e-12, "solution imag");
        ASSERT_EQ_DBL(xnorm, 3.0, 1.0e-12, "xnorm");
    }

    TEST_CASE("Complex 1x1 singular coefficient is clamped to SMIN");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 2;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double smin = 0.5;
        double ca = 1.0;
        double a[1] = {1.0};
        double d1 = 1.0;
        double d2 = 0.0;
        double b[2] = {2.0, -1.0};
        double wr = 1.0;
        double wi = 0.0;
        double x[2] = {0.0, 0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(1, info, "dlaln2 smin clamp info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaln2 smin clamp scale");
        ASSERT_EQ_DBL(x[0], 4.0, 1.0e-12, "dlaln2 smin clamp real");
        ASSERT_EQ_DBL(x[1], -2.0, 1.0e-12, "dlaln2 smin clamp imag");
        ASSERT_EQ_DBL(xnorm, 6.0, 1.0e-12, "dlaln2 smin clamp xnorm");
    }

    TEST_CASE("Real 1x1 system solve");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[1] = {2.0};
        double d1 = 1.0;
        double d2 = 0.0;
        double b[1] = {3.0};
        double wr = 1.0;
        double wi = 0.0;
        double x[1] = {0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "dlaln2 real 1x1 info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaln2 real 1x1 scale");
        ASSERT_EQ_DBL(x[0], 3.0, 1.0e-12, "dlaln2 real 1x1 solution");
        ASSERT_EQ_DBL(xnorm, 3.0, 1.0e-12, "dlaln2 real 1x1 xnorm");
    }

    TEST_CASE("Complex 2x2 non-transpose system solve");
    {
        int ltrans = 0;
        int na = 2;
        int nw = 2;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[4] = {2.0, 0.0, 0.0, 3.0};
        double d1 = 1.0;
        double d2 = 1.0;
        double b[4] = {2.0, 4.0, 1.0, -2.0};
        double wr = 1.0;
        double wi = 1.0;
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "dlaln2 2x2 info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaln2 2x2 scale");
        ASSERT_EQ_DBL(x[0], 0.5, 1.0e-12, "dlaln2 2x2 x1 real");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dlaln2 2x2 x2 real");
        ASSERT_EQ_DBL(x[2], 1.5, 1.0e-12, "dlaln2 2x2 x1 imag");
        ASSERT_EQ_DBL(x[3], 0.0, 1.0e-12, "dlaln2 2x2 x2 imag");
        ASSERT_EQ_DBL(xnorm, 2.0, 1.0e-12, "dlaln2 2x2 xnorm");
    }

    TEST_CASE("Complex 2x2 transpose system solve");
    {
        int ltrans = 1;
        int na = 2;
        int nw = 2;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[4] = {2.0, 0.0, 1.0, 3.0};
        double d1 = 0.0;
        double d2 = 0.0;
        double b[4] = {4.0, 11.0, 0.0, -3.0};
        double wr = 0.0;
        double wi = 0.0;
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "dlaln2 transpose info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaln2 transpose scale");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dlaln2 transpose x1 real");
        ASSERT_EQ_DBL(x[1], 3.0, 1.0e-12, "dlaln2 transpose x2 real");
        ASSERT_EQ_DBL(x[2], 0.0, 1.0e-12, "dlaln2 transpose x1 imag");
        ASSERT_EQ_DBL(x[3], -1.0, 1.0e-12, "dlaln2 transpose x2 imag");
        ASSERT_EQ_DBL(xnorm, 4.0, 1.0e-12, "dlaln2 transpose xnorm");
    }

    TEST_CASE("Real 2x2 non-transpose system solve");
    {
        int ltrans = 0;
        int na = 2;
        int nw = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[4] = {2.0, 0.0, 1.0, 3.0};
        double d1 = 0.0;
        double d2 = 0.0;
        double b[2] = {5.0, 6.0};
        double wr = 0.0;
        double wi = 0.0;
        double x[2] = {0.0, 0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "dlaln2 real 2x2 info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaln2 real 2x2 scale");
        ASSERT_EQ_DBL(x[0], 1.5, 1.0e-12, "dlaln2 real 2x2 x1");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dlaln2 real 2x2 x2");
        ASSERT_EQ_DBL(xnorm, 2.0, 1.0e-12, "dlaln2 real 2x2 xnorm");
    }

    TEST_CASE("Invalid NW reports argument error");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 0;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[1] = {0.0};
        double d1 = 0.0;
        double d2 = 0.0;
        double b[1] = {0.0};
        double wr = 0.0;
        double wi = 0.0;
        double x[1] = {0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(-3, info, "dlaln2 invalid nw info");
    }

    TEST_CASE("Invalid NA, LDA, LDB, and LDX report argument errors");
    {
        int ltrans = 0;
        int na = 3;
        int nw = 1;
        int lda = 3;
        int ldb = 3;
        int ldx = 3;
        int info = 0;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[9] = {0.0};
        double d1 = 0.0;
        double d2 = 0.0;
        double b[9] = {0.0};
        double wr = 0.0;
        double wi = 0.0;
        double x[9] = {0.0};
        double scale = 0.0;
        double xnorm = 0.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-2, info, "dlaln2 invalid na info");

        na = 2;
        lda = 1;
        ldb = 2;
        ldx = 2;
        info = 0;
        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-6, info, "dlaln2 invalid lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-9, info, "dlaln2 invalid ldb info");

        ldb = 2;
        ldx = 1;
        info = 0;
        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-12, info, "dlaln2 invalid ldx info");
    }

    TEST_CASE("Zero-size problem preserves output and reports empty norm");
    {
        int ltrans = 0;
        int na = 0;
        int nw = 2;
        int lda = 0;
        int ldb = 0;
        int ldx = 1;
        int info = -1;
        double smin = 1.0e-10;
        double ca = 1.0;
        double a[1] = {9.0};
        double d1 = 0.0;
        double d2 = 0.0;
        double b[1] = {7.0};
        double wr = 0.0;
        double wi = 0.0;
        double x[2] = {11.0, 13.0};
        double scale = 0.0;
        double xnorm = -1.0;

        dlaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "dlaln2 zero-size info");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaln2 zero-size scale");
        ASSERT_EQ_DBL(xnorm, 0.0, 1.0e-12, "dlaln2 zero-size xnorm");
        ASSERT_EQ_DBL(x[0], 11.0, 1.0e-12, "dlaln2 zero-size x0");
        ASSERT_EQ_DBL(x[1], 13.0, 1.0e-12, "dlaln2 zero-size x1");
    }
}

int main(void) {
    srand(42);
    test_dlaln2_basic();
    print_test_summary("dlaln2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
