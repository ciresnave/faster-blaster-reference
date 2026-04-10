/* Test for dlarrd_ */
#include "../test_common.h"

extern void dlarrd_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                    const int *il, const int *iu, double *gers, const double *reltol, const double *d, const double *e,
                    const double *e2, const double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr,
                    double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);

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
        double work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        int info = 0;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dlarrd invalid range info");
    }
    TEST_CASE("Selects values by index range");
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
        double d[4] = {1.0, 2.0, 4.0, 7.0};
        double e[4] = {0.2, 0.1, 0.3, 0.0};
        double e2[4] = {0.04, 0.01, 0.09, 0.0};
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
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd index info");
        ASSERT_EQ_INT(2, m, "dlarrd index count");
        ASSERT_EQ_INT(1, nsplit, "dlarrd index nsplit");
        ASSERT_EQ_INT(4, isplit[0], "dlarrd index isplit[0]");
        ASSERT_EQ_DBL(2.0, w[0], 0.0, "dlarrd index w[0]");
        ASSERT_EQ_DBL(4.0, w[1], 0.0, "dlarrd index w[1]");
        ASSERT_EQ_INT(2, indexw[0], "dlarrd index indexw[0]");
        ASSERT_EQ_INT(3, indexw[1], "dlarrd index indexw[1]");
        ASSERT_EQ_INT(1, iblock[0], "dlarrd index iblock[0]");
        ASSERT_EQ_DBL(2.0, wl, 0.0, "dlarrd index wl");
        ASSERT_EQ_DBL(4.0, wu, 0.0, "dlarrd index wu");
        ASSERT_TRUE(gers[0] < d[0] && gers[1] > d[0], "dlarrd gershgorin bounds filled");
    }
    TEST_CASE("Selects values by interval");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        double vl = 1.5;
        double vu = 4.5;
        int il = 0;
        int iu = 0;
        double gers[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double reltol = 1.0e-12;
        double d[4] = {1.0, 2.0, 4.0, 7.0};
        double e[4] = {0.2, 0.1, 0.3, 0.0};
        double e2[4] = {0.04, 0.01, 0.09, 0.0};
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
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd interval info");
        ASSERT_EQ_INT(2, m, "dlarrd interval count");
        ASSERT_EQ_DBL(2.0, w[0], 0.0, "dlarrd interval w[0]");
        ASSERT_EQ_DBL(4.0, w[1], 0.0, "dlarrd interval w[1]");
        ASSERT_EQ_DBL(2.0, wl, 0.0, "dlarrd interval wl");
        ASSERT_EQ_DBL(4.0, wu, 0.0, "dlarrd interval wu");
    }
}

int main(void) {
    srand(42);
    test_dlarrd_basic();
    print_test_summary("dlarrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
