/* Test for dlarrd_ */
#include "../test_common.h"
#include <math.h>

extern void dlarrd_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                    const int *il, const int *iu, double *gers, const double *reltol, const double *d, const double *e,
                    const double *e2, const double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr,
                    double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);

static double dlarrd_block1_small(void) {
    return 0.5 * (11.0 - sqrt(13.0));
}

static double dlarrd_block2_large(void) {
    return 0.5 * (3.0 + sqrt(2.0));
}

static void test_dlarrd_basic(void) {
    TEST_SUITE("dlarrd_ basic");
    TEST_CASE("Rejects invalid range selector");
    {
        char range = 'X';
        char order = 'E';
        int n = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double gers[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double reltol = 1.0e-12;
        double d[3] = {1.0, 2.0, 3.0};
        double e[3] = {0.1, 0.1, 0.0};
        double e2[3] = {0.01, 0.01, 0.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[3] = {0, 0, 0};
        int m = 0;
        double w[3] = {0.0, 0.0, 0.0};
        double werr[3] = {0.0, 0.0, 0.0};
        double wl = 0.0;
        double wu = 0.0;
        int iblock[3] = {0, 0, 0};
        int indexw[3] = {0, 0, 0};
        double work[12] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dlarrd invalid range info");
    }
    TEST_CASE("Rejects invalid upper index");
    {
        char range = 'I';
        char order = 'E';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 5;
        double gers[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double reltol = 1.0e-12;
        double d[4] = {4.0, 7.0, 1.0, 2.0};
        double e[4] = {1.0, 0.0, 0.5, 0.0};
        double e2[4] = {1.0, 0.0, 0.25, 0.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wl = 0.0;
        double wu = 0.0;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double work[16] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(-7, info, "dlarrd invalid iu info");
    }
    TEST_CASE("Selects coupled split-block eigenvalues by interval");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        double vl = 1.0;
        double vu = 5.0;
        int il = 0;
        int iu = 0;
        double gers[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double reltol = 1.0e-12;
        double d[4] = {4.0, 7.0, 1.0, 2.0};
        double e[4] = {1.0, 0.0, 0.5, 0.0};
        double e2[4] = {1.0, 0.0, 0.25, 0.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wl = 0.0;
        double wu = 0.0;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double work[16] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = -1;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd interval info");
        ASSERT_EQ_INT(2, nsplit, "dlarrd interval nsplit");
        ASSERT_EQ_INT(2, isplit[0], "dlarrd interval isplit[0]");
        ASSERT_EQ_INT(4, isplit[1], "dlarrd interval isplit[1]");
        ASSERT_EQ_INT(2, m, "dlarrd interval count");
        ASSERT_EQ_DBL(dlarrd_block2_large(), w[0], 1.0e-10, "dlarrd interval first eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block1_small(), w[1], 1.0e-10, "dlarrd interval second eigenvalue");
        ASSERT_EQ_INT(2, iblock[0], "dlarrd interval first block");
        ASSERT_EQ_INT(1, iblock[1], "dlarrd interval second block");
        ASSERT_EQ_INT(2, indexw[0], "dlarrd interval first index");
        ASSERT_EQ_INT(1, indexw[1], "dlarrd interval second index");
        ASSERT_EQ_DBL(vl, wl, 0.0, "dlarrd interval wl");
        ASSERT_EQ_DBL(vu, wu, 0.0, "dlarrd interval wu");
        ASSERT_EQ_DBL(3.0, gers[0], 0.0, "dlarrd gers[0]");
        ASSERT_EQ_DBL(5.0, gers[1], 0.0, "dlarrd gers[1]");
        ASSERT_TRUE(werr[0] >= pivmin && werr[1] >= pivmin, "dlarrd interval error bounds populated");
    }
    TEST_CASE("Selects global indices but preserves block order");
    {
        char range = 'I';
        char order = 'B';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double gers[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double reltol = 1.0e-12;
        double d[4] = {4.0, 7.0, 1.0, 2.0};
        double e[4] = {1.0, 0.0, 0.5, 0.0};
        double e2[4] = {1.0, 0.0, 0.25, 0.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wl = 0.0;
        double wu = 0.0;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double work[16] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = -1;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd index info");
        ASSERT_EQ_INT(2, m, "dlarrd index count");
        ASSERT_EQ_DBL(dlarrd_block1_small(), w[0], 1.0e-10, "dlarrd block-order first eigenvalue");
        ASSERT_EQ_DBL(dlarrd_block2_large(), w[1], 1.0e-10, "dlarrd block-order second eigenvalue");
        ASSERT_EQ_INT(1, iblock[0], "dlarrd block-order first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarrd block-order second block");
        ASSERT_EQ_INT(1, indexw[0], "dlarrd block-order first index");
        ASSERT_EQ_INT(2, indexw[1], "dlarrd block-order second index");
        ASSERT_TRUE(wl < dlarrd_block2_large(), "dlarrd index lower bound brackets wanted eigenvalues");
        ASSERT_TRUE(wu > dlarrd_block1_small(), "dlarrd index upper bound brackets wanted eigenvalues");
    }
    TEST_CASE("Quick return for empty matrix");
    {
        char range = 'I';
        char order = 'E';
        int n = 0;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 0;
        double reltol = 1.0e-12;
        double pivmin = 1.0e-12;
        int nsplit = -1;
        int m = -1;
        double wl = -1.0;
        double wu = -1.0;
        int info = -1;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, NULL, &reltol, NULL, NULL, NULL, &pivmin, &nsplit, NULL, &m,
                NULL, NULL, &wl, &wu, NULL, NULL, NULL, NULL, &info);

        ASSERT_EQ_INT(0, info, "dlarrd empty info");
        ASSERT_EQ_INT(0, nsplit, "dlarrd empty nsplit");
        ASSERT_EQ_INT(0, m, "dlarrd empty count");
    }
}

int main(void) {
    srand(42);
    test_dlarrd_basic();
    print_test_summary("dlarrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
