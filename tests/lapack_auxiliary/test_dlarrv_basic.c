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
    TEST_CASE("Builds canonical eigenvectors for requested indices");
    {
        int n = 3;
        double vl = 0.0;
        double vu = 0.0;
        double d[3] = {1.0, 2.0, 3.0};
        double l[3] = {0.0, 0.0, 0.0};
        double pivmin = 1.0e-12;
        int isplit[1] = {3};
        int m = 2;
        int dol = 1;
        int dou = 2;
        double minrgp = 0.0;
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double w[2] = {1.0, 3.0};
        double werr[2] = {0.0, 0.0};
        double wgap[2] = {0.0, 0.25};
        int iblock[2] = {0, 1};
        int indexw[2] = {1, 3};
        double gers[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double z[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int ldz = 3;
        int isuppz[4] = {0, 0, 0, 0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dlarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrv canonical info");
        ASSERT_EQ_DBL(1.0, z[0], 0.0, "dlarrv first basis entry");
        ASSERT_EQ_DBL(1.0, z[5], 0.0, "dlarrv second basis entry");
        ASSERT_EQ_INT(1, isuppz[0], "dlarrv first support lower");
        ASSERT_EQ_INT(1, isuppz[1], "dlarrv first support upper");
        ASSERT_EQ_INT(3, isuppz[2], "dlarrv second support lower");
        ASSERT_EQ_INT(3, isuppz[3], "dlarrv second support upper");
        ASSERT_EQ_INT(1, iblock[0], "dlarrv default block assignment");
        ASSERT_EQ_DBL(1.0e-12, minrgp, 0.0, "dlarrv minrgp tracks pivmin");
    }
}

int main(void) {
    srand(42);
    test_dlarrv_basic();
    print_test_summary("dlarrv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
