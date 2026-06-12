/* Test for dlarrv_ */
#include "../test_common.h"

extern void dlarrv_(int *n, double *vl, double *vu, double *d, double *l, double *pivmin, int *isplit, int *m, int *dol,
                    int *dou, double *minrgp, double *rtol1, double *rtol2, double *w, double *werr, double *wgap,
                    int *iblock, int *indexw, double *gers, double *z, int *ldz, int *isuppz, double *work, int *iwork,
                    int *info);

static void test_dlarrv_basic(void) {
    TEST_SUITE("dlarrv_ basic");
    TEST_CASE("Rejects leading dimension smaller than n");
    {
        int n = 3;
        double vl = 0.0;
        double vu = 0.0;
        double d[3] = {1.0, 2.0, 3.0};
        double l[3] = {0.0, 0.0, 0.0};
        double pivmin = 1.0e-12;
        int isplit[1] = {3};
        int m = 1;
        int dol = 1;
        int dou = 1;
        double minrgp = 0.0;
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double w[1] = {1.0};
        double werr[1] = {0.0};
        double wgap[1] = {0.0};
        int iblock[1] = {1};
        int indexw[1] = {1};
        double gers[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double z[2] = {0.0, 0.0};
        int ldz = 2;
        int isuppz[2] = {0, 0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dlarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        ASSERT_EQ_INT(-21, info, "dlarrv invalid ldz info");
    }
    TEST_CASE("Builds orthonormal eigenvectors for a coupled 2x2 block");
    {
        int n = 2;
        double vl = 1.0;
        double vu = 6.0;
        double d[2] = {2.0, 4.5};
        double l[2] = {0.5, 0.0};
        double pivmin = 1.0e-12;
        int isplit[1] = {2};
        int m = 2;
        int dol = 1;
        int dou = 2;
        double minrgp = 0.25;
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double w[2] = {1.6, 5.4};
        double werr[2] = {0.2, 0.2};
        double wgap[2] = {0.0, 0.0};
        int iblock[2] = {1, 1};
        int indexw[2] = {1, 2};
        double gers[4] = {1.0, 3.0, 4.0, 6.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        int ldz = 2;
        int isuppz[4] = {0, 0, 0, 0};
        double work[24] = {0.0};
        int iwork[14] = {0};
        int info = -1;
        double norm0;
        double norm1;
        double dot01;
        double residual0_row0;
        double residual0_row1;
        double residual1_row0;
        double residual1_row1;

        dlarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        norm0 = z[0] * z[0] + z[1] * z[1];
        norm1 = z[2] * z[2] + z[3] * z[3];
        dot01 = z[0] * z[2] + z[1] * z[3];
        residual0_row0 = 2.0 * z[0] + z[1] - w[0] * z[0];
        residual0_row1 = z[0] + 5.0 * z[1] - w[0] * z[1];
        residual1_row0 = 2.0 * z[2] + z[3] - w[1] * z[2];
        residual1_row1 = z[2] + 5.0 * z[3] - w[1] * z[3];

        ASSERT_EQ_INT(0, info, "dlarrv coupled info");
        ASSERT_EQ_DBL(1.6972243622680054, w[0], 1.0e-12, "dlarrv first eigenvalue");
        ASSERT_EQ_DBL(5.302775637731995, w[1], 1.0e-12, "dlarrv second eigenvalue");
        ASSERT_EQ_DBL(1.0, norm0, 1.0e-12, "dlarrv first vector norm");
        ASSERT_EQ_DBL(1.0, norm1, 1.0e-12, "dlarrv second vector norm");
        ASSERT_EQ_DBL(0.0, dot01, 1.0e-12, "dlarrv orthogonality");
        ASSERT_EQ_DBL(0.0, residual0_row0, 1.0e-12, "dlarrv first residual row0");
        ASSERT_EQ_DBL(0.0, residual0_row1, 1.0e-12, "dlarrv first residual row1");
        ASSERT_EQ_DBL(0.0, residual1_row0, 1.0e-12, "dlarrv second residual row0");
        ASSERT_EQ_DBL(0.0, residual1_row1, 1.0e-12, "dlarrv second residual row1");
        ASSERT_EQ_INT(1, isuppz[0], "dlarrv first support lower");
        ASSERT_EQ_INT(2, isuppz[1], "dlarrv first support upper");
        ASSERT_EQ_INT(1, isuppz[2], "dlarrv second support lower");
        ASSERT_EQ_INT(2, isuppz[3], "dlarrv second support upper");
        ASSERT_TRUE(wgap[0] > 3.0, "dlarrv updates first gap");
    }
    TEST_CASE("Honors DOL/DOU within split blocks");
    {
        int n = 3;
        double vl = 0.5;
        double vu = 6.0;
        double d[3] = {1.0, 2.0, 4.5};
        double l[3] = {0.0, 0.5, 0.0};
        double pivmin = 1.0e-12;
        int isplit[2] = {1, 3};
        int m = 2;
        int dol = 2;
        int dou = 2;
        double minrgp = 0.25;
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double w[2] = {1.0, 5.4};
        double werr[2] = {0.0, 0.1};
        double wgap[2] = {0.0, 0.0};
        int iblock[2] = {1, 2};
        int indexw[2] = {1, 2};
        double gers[6] = {1.0, 1.0, 1.0, 3.0, 4.0, 6.0};
        double z[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int ldz = 3;
        int isuppz[4] = {0, 0, 0, 0};
        double work[36] = {0.0};
        int iwork[21] = {0};
        int info = -1;
        double residual_row0;
        double residual_row1;
        double residual_row2;

        dlarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        residual_row0 = 1.0 * z[3] - w[1] * z[3];
        residual_row1 = 2.0 * z[4] + z[5] - w[1] * z[4];
        residual_row2 = z[4] + 5.0 * z[5] - w[1] * z[5];

        ASSERT_EQ_INT(0, info, "dlarrv split info");
        ASSERT_EQ_DBL(0.0, z[0], 0.0, "dlarrv leaves first column row0 zero");
        ASSERT_EQ_DBL(0.0, z[1], 0.0, "dlarrv leaves first column row1 zero");
        ASSERT_EQ_DBL(0.0, z[2], 0.0, "dlarrv leaves first column row2 zero");
        ASSERT_EQ_DBL(0.0, z[3], 1.0e-12, "dlarrv split vector row0");
        ASSERT_EQ_DBL(5.302775637731995, w[1], 1.0e-12, "dlarrv split eigenvalue");
        ASSERT_EQ_DBL(0.0, residual_row0, 1.0e-12, "dlarrv split residual row0");
        ASSERT_EQ_DBL(0.0, residual_row1, 1.0e-12, "dlarrv split residual row1");
        ASSERT_EQ_DBL(0.0, residual_row2, 1.0e-12, "dlarrv split residual row2");
        ASSERT_EQ_INT(0, isuppz[0], "dlarrv unselected support lower");
        ASSERT_EQ_INT(0, isuppz[1], "dlarrv unselected support upper");
        ASSERT_EQ_INT(2, isuppz[2], "dlarrv split support lower");
        ASSERT_EQ_INT(3, isuppz[3], "dlarrv split support upper");
    }
}

int main(void) {
    srand(42);
    test_dlarrv_basic();
    print_test_summary("dlarrv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
