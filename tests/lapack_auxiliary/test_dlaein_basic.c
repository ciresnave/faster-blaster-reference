#include "../test_common.h"
#include <math.h>

extern void dlaein_(int *rightv, int *noinit, int *n, double *h, int *ldh, double *wr, double *wi, double *vr,
                    double *vi, double *b, int *ldb, double *work, double *eps3, double *smlnum, double *bignum,
                    int *info);

static double residual_norm_2x2_real(double *h, int ldh, double wr, double wi, const double *vr, const double *vi) {
    double rv0 = (h[0] * vr[0] + h[ldh] * vr[1]) - ((wr * vr[0]) - (wi * vi[0]));
    double iv0 = (h[0] * vi[0] + h[ldh] * vi[1]) - ((wr * vi[0]) + (wi * vr[0]));
    double rv1 = (h[1] * vr[0] + h[ldh + 1] * vr[1]) - ((wr * vr[1]) - (wi * vi[1]));
    double iv1 = (h[1] * vi[0] + h[ldh + 1] * vi[1]) - ((wr * vi[1]) + (wi * vr[1]));
    return fabs(rv0) + fabs(iv0) + fabs(rv1) + fabs(iv1);
}

static void test_dlaein_basic(void) {
    TEST_SUITE("dlaein_ basic");

    TEST_CASE("Rejects negative order");
    {
        int rightv = 1;
        int noinit = 1;
        int n = -1;
        int ldh = 1;
        int ldb = 1;
        int info = 0;
        double h[1] = {0.0};
        double wr = 0.0;
        double wi = 0.0;
        double vr[1] = {9.0};
        double vi[1] = {8.0};
        double b[1] = {7.0};
        double work[1] = {6.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;
        double bignum = 1.0E300;

        dlaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);

        ASSERT_EQ_INT(-3, info, "dlaein_ reports invalid n");
        ASSERT_EQ_DBL(vr[0], 9.0, 0.0, "dlaein_ leaves vr unchanged on invalid n");
        ASSERT_EQ_DBL(vi[0], 8.0, 0.0, "dlaein_ leaves vi unchanged on invalid n");
    }

    TEST_CASE("Rejects undersized leading dimensions");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 2;
        int ldh = 1;
        int ldb = 2;
        int info = 0;
        double h[4] = {2.0, 0.0, 0.0, 5.0};
        double wr = 2.0;
        double wi = 0.0;
        double vr[2] = {1.0, 2.0};
        double vi[2] = {3.0, 4.0};
        double b[4] = {0.0, 0.0, 0.0, 0.0};
        double work[2] = {0.0, 0.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;
        double bignum = 1.0E300;

        dlaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);
        ASSERT_EQ_INT(-5, info, "dlaein_ reports invalid ldh");

        ldh = 2;
        ldb = 1;
        info = 0;
        dlaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);
        ASSERT_EQ_INT(-11, info, "dlaein_ reports invalid ldb");
    }

    TEST_CASE("1x1 real inverse iteration eigenvector");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 1;
        int ldh = 1;
        int ldb = 1;
        int info = -1;
        double h[1] = {2.0};
        double wr = 2.0;
        double wi = 0.0;
        double vr[1] = {0.0};
        double vi[1] = {0.0};
        double b[1] = {0.0};
        double work[1] = {0.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;
        double bignum = 1.0E300;

        dlaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);

        ASSERT_EQ_INT(0, info, "dlaein info");
        ASSERT_EQ_DBL(vr[0], 1.0, 1.0e-12, "eigenvector real part");
        ASSERT_EQ_DBL(vi[0], 0.0, 1.0e-12, "eigenvector imaginary part");
    }

    TEST_CASE("Finds the eigenvector for the second diagonal entry of a 2x2 matrix");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 2;
        int ldh = 2;
        int ldb = 2;
        int info = -1;
        double h[4] = {2.0, 0.0, 0.0, 5.0};
        double wr = 5.0;
        double wi = 0.0;
        double vr[2] = {0.0, 0.0};
        double vi[2] = {0.0, 0.0};
        double b[4] = {11.0, 12.0, 13.0, 14.0};
        double work[2] = {21.0, 22.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;
        double bignum = 1.0E300;

        dlaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);

        ASSERT_EQ_INT(0, info, "dlaein_ succeeds for a diagonal 2x2 eigenproblem");
        ASSERT_TRUE(fabs(vr[1]) > 0.5, "dlaein_ returns an eigenvector with nonzero second component");
        ASSERT_TRUE(fabs(vr[0]) < 1.0e-10, "dlaein_ suppresses the first component for the second eigenvalue");
        ASSERT_EQ_DBL(vi[0], 0.0, 1.0e-12, "dlaein_ keeps the first imaginary component zero");
        ASSERT_EQ_DBL(vi[1], 0.0, 1.0e-12, "dlaein_ keeps the second imaginary component zero");
        ASSERT_EQ_DBL(residual_norm_2x2_real(h, ldh, wr, wi, vr, vi), 0.0, 1.0e-10,
                      "dlaein_ returns a residual-free eigenvector for a diagonal matrix");
    }
}

int main(void) {
    srand(42);
    test_dlaein_basic();
    print_test_summary("dlaein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
