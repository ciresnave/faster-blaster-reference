/* Test for dlarrk_ */
#include "../test_common.h"

extern void dlarrk_(int *n, int *iw, double *gl, double *gu, double *d, double *e2, double *pivmin, double *reltol,
                    double *w, double *werr, int *info);

static double dlarrk_eigen_lo(void) {
    return 1.6972243622680054;
}

static double dlarrk_eigen_hi(void) {
    return 5.302775637731995;
}

static void test_dlarrk_basic(void) {
    TEST_SUITE("dlarrk_ basic");
    TEST_CASE("Quick returns for empty input");
    {
        int n = 0;
        int iw = 1;
        double gl = 0.0;
        double gu = 0.0;
        double d[1] = {0.0};
        double e2[1] = {0.0};
        double pivmin = 1.0e-12;
        double reltol = 1.0e-12;
        double w = 7.0;
        double werr = 9.0;
        int info = -1;

        dlarrk_(&n, &iw, &gl, &gu, d, e2, &pivmin, &reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "dlarrk empty info");
        ASSERT_EQ_DBL(7.0, w, 0.0, "dlarrk leaves eigenvalue untouched on quick return");
        ASSERT_EQ_DBL(9.0, werr, 0.0, "dlarrk leaves error untouched on quick return");
    }
    TEST_CASE("Refines the lower eigenvalue of a coupled 2x2 tridiagonal");
    {
        int n = 2;
        int iw = 1;
        double gl = 1.0;
        double gu = 2.4;
        double d[2] = {2.0, 5.0};
        double e2[2] = {1.0, 0.0};
        double pivmin = 1.0e-12;
        double reltol = 1.0e-12;
        double w = 0.0;
        double werr = 0.0;
        int info = -1;

        dlarrk_(&n, &iw, &gl, &gu, d, e2, &pivmin, &reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "dlarrk lower eigenvalue info");
        ASSERT_EQ_DBL(dlarrk_eigen_lo(), w, 1.0e-12, "dlarrk lower eigenvalue");
        ASSERT_TRUE(werr > 0.0, "dlarrk lower error bound positive");
    }
    TEST_CASE("Refines the upper eigenvalue of a coupled 2x2 tridiagonal");
    {
        int n = 2;
        int iw = 2;
        double gl = 4.7;
        double gu = 5.6;
        double d[2] = {2.0, 5.0};
        double e2[2] = {1.0, 0.0};
        double pivmin = 1.0e-12;
        double reltol = 1.0e-12;
        double w = 0.0;
        double werr = 0.0;
        int info = -1;

        dlarrk_(&n, &iw, &gl, &gu, d, e2, &pivmin, &reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "dlarrk upper eigenvalue info");
        ASSERT_EQ_DBL(dlarrk_eigen_hi(), w, 1.0e-12, "dlarrk upper eigenvalue");
        ASSERT_TRUE(werr > 0.0, "dlarrk upper error bound positive");
    }
}

int main(void) {
    srand(42);
    test_dlarrk_basic();
    print_test_summary("dlarrk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
