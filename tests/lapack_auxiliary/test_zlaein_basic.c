#include "../test_common.h"

extern void zlaein_(int *rightv, int *noinit, int *n, double _Complex *h, int *ldh, double _Complex *w,
                    double _Complex *v, double _Complex *b, int *ldb, double *rwork, double *eps3, double *smlnum,
                    int *info);

static double residual_norm_2x2_complex_double(const double _Complex *h, int ldh, double _Complex w,
                                               const double _Complex *v) {
    double _Complex r0 = (h[0] * v[0] + h[ldh] * v[1]) - (w * v[0]);
    double _Complex r1 = (h[1] * v[0] + h[ldh + 1] * v[1]) - (w * v[1]);
    return cabs(r0) + cabs(r1);
}

static void test_zlaein_basic(void) {
    TEST_SUITE("zlaein_ basic");

    TEST_CASE("Rejects negative order and undersized leading dimensions");
    {
        int rightv = 1;
        int noinit = 1;
        int n = -1;
        int ldh = 1;
        int ldb = 1;
        int info = 0;
        double _Complex h[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex w = 0.0 + (0.0 * _Complex_I);
        double _Complex v[1] = {9.0 + (1.0 * _Complex_I)};
        double _Complex b[1] = {7.0 + (0.0 * _Complex_I)};
        double rwork[1] = {6.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;

        zlaein_(&rightv, &noinit, &n, h, &ldh, &w, v, b, &ldb, rwork, &eps3, &smlnum, &info);

        ASSERT_EQ_INT(-3, info, "zlaein_ reports invalid n");
        ASSERT_TRUE(cabs(v[0] - (9.0 + (1.0 * _Complex_I))) == 0.0, "zlaein_ leaves v unchanged on invalid n");

        n = 2;
        ldh = 1;
        ldb = 2;
        info = 0;
        double _Complex h2[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                 5.0 + (2.0 * _Complex_I)};
        double _Complex v2[2] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I)};
        double _Complex b2[4] = {0};
        double rwork2[2] = {0.0, 0.0};
        zlaein_(&rightv, &noinit, &n, h2, &ldh, &w, v2, b2, &ldb, rwork2, &eps3, &smlnum, &info);
        ASSERT_EQ_INT(-5, info, "zlaein_ reports invalid ldh");

        ldh = 2;
        ldb = 1;
        info = 0;
        zlaein_(&rightv, &noinit, &n, h2, &ldh, &w, v2, b2, &ldb, rwork2, &eps3, &smlnum, &info);
        ASSERT_EQ_INT(-9, info, "zlaein_ reports invalid ldb");
    }

    TEST_CASE("1x1 complex inverse iteration eigenvector");
    {
        int rightv = 1;
        int noinit = 0;
        int n = 1;
        int ldh = 1;
        int ldb = 1;
        int info = -1;
        double _Complex h[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex w = 2.1 + (0.0 * _Complex_I);
        double _Complex v[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;

        zlaein_(&rightv, &noinit, &n, h, &ldh, &w, v, b, &ldb, rwork, &eps3, &smlnum, &info);

        ASSERT_EQ_INT(0, info, "zlaein info");
        ASSERT_TRUE(cabs(v[0]) > 0.0, "nonzero eigenvector");
    }

    TEST_CASE("Finds the eigenvector for the second diagonal entry of a 2x2 matrix");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 2;
        int ldh = 2;
        int ldb = 2;
        int info = -1;
        double _Complex h[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (2.0 * _Complex_I)};
        double _Complex w = 5.0 + (2.0 * _Complex_I);
        double _Complex v[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex b[4] = {11.0 + (0.0 * _Complex_I), 12.0 + (0.0 * _Complex_I), 13.0 + (0.0 * _Complex_I),
                                14.0 + (0.0 * _Complex_I)};
        double rwork[2] = {21.0, 22.0};
        double eps3 = 1.0E-12;
        double smlnum = 1.0E-300;

        zlaein_(&rightv, &noinit, &n, h, &ldh, &w, v, b, &ldb, rwork, &eps3, &smlnum, &info);

        ASSERT_EQ_INT(0, info, "zlaein_ succeeds for a diagonal 2x2 eigenproblem");
        ASSERT_TRUE(cabs(v[1]) > 0.5, "zlaein_ returns an eigenvector with nonzero second component");
        ASSERT_TRUE(cabs(v[0]) < 1.0e-10, "zlaein_ suppresses the first component for the second eigenvalue");
        ASSERT_EQ_DBL(residual_norm_2x2_complex_double(h, ldh, w, v), 0.0, 1.0e-10,
                      "zlaein_ returns a residual-free eigenvector for a diagonal matrix");
    }
}

int main(void) {
    srand(42);
    test_zlaein_basic();
    print_test_summary("zlaein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
