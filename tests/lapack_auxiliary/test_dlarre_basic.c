/* Test for dlarre_ */
#include "../test_common.h"

extern void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                    double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                    double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work,
                    int *iwork, int *info);

static void test_dlarre_basic(void) {
    TEST_SUITE("dlarre_ basic");
    TEST_CASE("Rejects invalid range selector");
    {
        char range = 'X';
        int n = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double d[2] = {1.0, 2.0};
        double e[2] = {0.0, 0.0};
        double e2[2] = {0.0, 0.0};
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[1] = {0};
        int m = 0;
        double w[2] = {0.0, 0.0};
        double werr[2] = {0.0, 0.0};
        double wgap[2] = {0.0, 0.0};
        int iblock[2] = {0, 0};
        int indexw[2] = {0, 0};
        double gers[4] = {0.0, 0.0, 0.0, 0.0};
        double pivmin = 0.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "dlarre invalid range info");
    }
    TEST_CASE("Selects values by interval");
    {
        char range = 'V';
        int n = 4;
        double vl = 1.5;
        double vu = 3.5;
        int il = 1;
        int iu = 1;
        double d[4] = {1.0, 2.0, 3.0, 5.0};
        double e[4] = {0.0, 0.0, 0.0, 0.0};
        double e2[4] = {0.0, 0.0, 0.0, 0.0};
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[1] = {0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wgap[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double gers[8] = {0.0};
        double pivmin = 0.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = -1;

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre interval info");
        ASSERT_EQ_INT(2, m, "dlarre interval count");
        ASSERT_EQ_DBL(2.0, w[0], 0.0, "dlarre first selected value");
        ASSERT_EQ_DBL(3.0, w[1], 0.0, "dlarre second selected value");
        ASSERT_EQ_INT(1, nsplit, "dlarre nsplit");
    }
}

int main(void) {
    srand(42);
    test_dlarre_basic();
    print_test_summary("dlarre_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
