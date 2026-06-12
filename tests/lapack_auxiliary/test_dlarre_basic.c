/* Test for dlarre_ */
#include "../test_common.h"

extern void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                    double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                    double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work,
                    int *iwork, int *info);

static void dlarre_fill_split_matrix(double *d, double *e, double *e2) {
    d[0] = 4.0;
    d[1] = 7.0;
    d[2] = 1.0;
    d[3] = 2.0;
    e[0] = 1.0;
    e[1] = 0.0;
    e[2] = 0.5;
    e[3] = 0.0;
    e2[0] = 1.0;
    e2[1] = 0.0;
    e2[2] = 0.25;
    e2[3] = 0.0;
}

static double dlarre_block1_lo(void) {
    return 3.6972243622680054;
}

static double dlarre_block1_hi(void) {
    return 7.302775637731995;
}

static double dlarre_block2_lo(void) {
    return 0.7928932188134524;
}

static double dlarre_block2_hi(void) {
    return 2.2071067811865475;
}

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
    TEST_CASE("Rejects invalid upper index");
    {
        char range = 'I';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 5;
        double d[4] = {0.0, 0.0, 0.0, 0.0};
        double e[4] = {0.0, 0.0, 0.0, 0.0};
        double e2[4] = {0.0, 0.0, 0.0, 0.0};
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wgap[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double gers[8] = {0.0};
        double pivmin = 0.0;
        double work[24] = {0.0};
        int iwork[20] = {0};
        int info = 0;

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(-6, info, "dlarre invalid iu info");
    }
    TEST_CASE("Finds split blocks and block ordered gaps");
    {
        char range = 'A';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 4;
        double d[4];
        double e[4];
        double e2[4];
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wgap[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double gers[8] = {0.0};
        double pivmin = 0.0;
        double work[24] = {0.0};
        int iwork[20] = {0};
        int info = -1;

        dlarre_fill_split_matrix(d, e, e2);
        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre all info");
        ASSERT_EQ_INT(4, m, "dlarre all count");
        ASSERT_EQ_INT(2, nsplit, "dlarre split count");
        ASSERT_EQ_INT(2, isplit[0], "dlarre first split");
        ASSERT_EQ_INT(4, isplit[1], "dlarre second split");
        ASSERT_EQ_DBL(0.5, pivmin, 1.0e-12, "dlarre pivmin");
        ASSERT_EQ_DBL(dlarre_block1_lo(), w[0], 1.0e-12, "dlarre block1 lower eigenvalue");
        ASSERT_EQ_DBL(dlarre_block1_hi(), w[1], 1.0e-12, "dlarre block1 upper eigenvalue");
        ASSERT_EQ_DBL(dlarre_block2_lo(), w[2], 1.0e-12, "dlarre block2 lower eigenvalue");
        ASSERT_EQ_DBL(dlarre_block2_hi(), w[3], 1.0e-12, "dlarre block2 upper eigenvalue");
        ASSERT_EQ_INT(1, iblock[0], "dlarre block1 id lower");
        ASSERT_EQ_INT(1, iblock[1], "dlarre block1 id upper");
        ASSERT_EQ_INT(2, iblock[2], "dlarre block2 id lower");
        ASSERT_EQ_INT(2, iblock[3], "dlarre block2 id upper");
        ASSERT_EQ_INT(1, indexw[0], "dlarre block1 lower index");
        ASSERT_EQ_INT(2, indexw[1], "dlarre block1 upper index");
        ASSERT_EQ_INT(1, indexw[2], "dlarre block2 lower index");
        ASSERT_EQ_INT(2, indexw[3], "dlarre block2 upper index");
        ASSERT_EQ_DBL(3.605551275463989, wgap[0], 1.0e-12, "dlarre block1 forward gap");
        ASSERT_EQ_DBL(3.605551275463989, wgap[1], 1.0e-12, "dlarre block1 terminal gap");
        ASSERT_EQ_DBL(1.4142135623730951, wgap[2], 1.0e-12, "dlarre block2 forward gap");
        ASSERT_EQ_DBL(1.4142135623730951, wgap[3], 1.0e-12, "dlarre block2 terminal gap");
        ASSERT_EQ_DBL(3.0, gers[0], 1.0e-12, "dlarre Gershgorin lower 1");
        ASSERT_EQ_DBL(5.0, gers[1], 1.0e-12, "dlarre Gershgorin upper 1");
        ASSERT_EQ_DBL(6.0, gers[2], 1.0e-12, "dlarre Gershgorin lower 2");
        ASSERT_EQ_DBL(8.0, gers[3], 1.0e-12, "dlarre Gershgorin upper 2");
        ASSERT_EQ_DBL(0.5, gers[4], 1.0e-12, "dlarre Gershgorin lower 3");
        ASSERT_EQ_DBL(1.5, gers[5], 1.0e-12, "dlarre Gershgorin upper 3");
        ASSERT_EQ_DBL(1.5, gers[6], 1.0e-12, "dlarre Gershgorin lower 4");
        ASSERT_EQ_DBL(2.5, gers[7], 1.0e-12, "dlarre Gershgorin upper 4");
        ASSERT_EQ_DBL(0.0, e[1], 0.0, "dlarre zeroed split offdiagonal");
        ASSERT_EQ_DBL(0.0, e2[1], 0.0, "dlarre zeroed split square");
    }
    TEST_CASE("Selects interval in block order");
    {
        char range = 'V';
        int n = 4;
        double vl = 1.0;
        double vu = 5.0;
        int il = 1;
        int iu = 1;
        double d[4];
        double e[4];
        double e2[4];
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wgap[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double gers[8] = {0.0};
        double pivmin = 0.0;
        double work[24] = {0.0};
        int iwork[20] = {0};
        int info = -1;

        dlarre_fill_split_matrix(d, e, e2);
        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre interval info");
        ASSERT_EQ_INT(2, m, "dlarre interval count");
        ASSERT_EQ_DBL(dlarre_block1_lo(), w[0], 1.0e-12, "dlarre interval first value");
        ASSERT_EQ_DBL(dlarre_block2_hi(), w[1], 1.0e-12, "dlarre interval second value");
        ASSERT_EQ_INT(1, iblock[0], "dlarre interval first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarre interval second block");
        ASSERT_EQ_INT(1, indexw[0], "dlarre interval first index");
        ASSERT_EQ_INT(2, indexw[1], "dlarre interval second index");
    }
    TEST_CASE("Selects global indices and preserves block order");
    {
        char range = 'I';
        int n = 4;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double d[4];
        double e[4];
        double e2[4];
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wgap[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double gers[8] = {0.0};
        double pivmin = 0.0;
        double work[24] = {0.0};
        int iwork[20] = {0};
        int info = -1;

        dlarre_fill_split_matrix(d, e, e2);
        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre index info");
        ASSERT_EQ_INT(2, m, "dlarre index count");
        ASSERT_EQ_DBL(dlarre_block1_lo(), w[0], 1.0e-12, "dlarre index first value");
        ASSERT_EQ_DBL(dlarre_block2_hi(), w[1], 1.0e-12, "dlarre index second value");
        ASSERT_EQ_INT(1, iblock[0], "dlarre index first block");
        ASSERT_EQ_INT(2, iblock[1], "dlarre index second block");
        ASSERT_EQ_INT(1, indexw[0], "dlarre index first local index");
        ASSERT_EQ_INT(2, indexw[1], "dlarre index second local index");
    }
    TEST_CASE("Quick returns on empty matrix");
    {
        char range = 'A';
        int n = 0;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double spltol = 0.0;
        int nsplit = -1;
        int isplit[1] = {0};
        int m = -1;
        double w[1] = {0.0};
        double werr[1] = {0.0};
        double wgap[1] = {0.0};
        int iblock[1] = {0};
        int indexw[1] = {0};
        double gers[2] = {0.0, 0.0};
        double pivmin = -1.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = -1;

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre empty info");
        ASSERT_EQ_INT(0, m, "dlarre empty count");
        ASSERT_EQ_INT(0, nsplit, "dlarre empty split count");
        ASSERT_EQ_DBL(0.0, pivmin, 0.0, "dlarre empty pivmin");
    }
}

int main(void) {
    srand(42);
    test_dlarre_basic();
    print_test_summary("dlarre_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
