/* Test for slarre_ */
#include "../test_common.h"

extern void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                    float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w, float *werr,
                    float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork,
                    int *info);

static void slarre_fill_split_matrix(float *d, float *e, float *e2) {
    d[0] = 4.0F;
    d[1] = 7.0F;
    d[2] = 1.0F;
    d[3] = 2.0F;
    e[0] = 1.0F;
    e[1] = 0.0F;
    e[2] = 0.5F;
    e[3] = 0.0F;
    e2[0] = 1.0F;
    e2[1] = 0.0F;
    e2[2] = 0.25F;
    e2[3] = 0.0F;
}

static float slarre_block1_lo(void) {
    return 3.6972244F;
}

static float slarre_block1_hi(void) {
    return 7.3027759F;
}

static float slarre_block2_lo(void) {
    return 0.79289323F;
}

static float slarre_block2_hi(void) {
    return 2.2071068F;
}

static void test_slarre_basic(void) {
    TEST_SUITE("slarre_ basic");
    TEST_CASE("Rejects invalid range selector");
    {
        char range = 'X';
        int n = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float d[2] = {1.0F, 2.0F};
        float e[2] = {0.0F, 0.0F};
        float e2[2] = {0.0F, 0.0F};
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[1] = {0};
        int m = 0;
        float w[2] = {0.0F, 0.0F};
        float werr[2] = {0.0F, 0.0F};
        float wgap[2] = {0.0F, 0.0F};
        int iblock[2] = {0, 0};
        int indexw[2] = {0, 0};
        float gers[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float pivmin = 0.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "slarre invalid range info");
    }
    TEST_CASE("Rejects invalid upper index");
    {
        char range = 'I';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 5;
        float d[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float e[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float e2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wgap[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float gers[8] = {0.0F};
        float pivmin = 0.0F;
        float work[24] = {0.0F};
        int iwork[20] = {0};
        int info = 0;

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(-6, info, "slarre invalid iu info");
    }
    TEST_CASE("Finds split blocks and block ordered gaps");
    {
        char range = 'A';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 4;
        float d[4];
        float e[4];
        float e2[4];
        float rtol1 = 1.0e-5F;
        float rtol2 = 1.0e-5F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wgap[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float gers[8] = {0.0F};
        float pivmin = 0.0F;
        float work[24] = {0.0F};
        int iwork[20] = {0};
        int info = -1;

        slarre_fill_split_matrix(d, e, e2);
        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre all info");
        ASSERT_EQ_INT(4, m, "slarre all count");
        ASSERT_EQ_INT(2, nsplit, "slarre split count");
        ASSERT_EQ_INT(2, isplit[0], "slarre first split");
        ASSERT_EQ_INT(4, isplit[1], "slarre second split");
        ASSERT_EQ_FLT(0.5F, pivmin, 1.0e-6F, "slarre pivmin");
        ASSERT_EQ_FLT(slarre_block1_lo(), w[0], 1.0e-5F, "slarre block1 lower eigenvalue");
        ASSERT_EQ_FLT(slarre_block1_hi(), w[1], 1.0e-5F, "slarre block1 upper eigenvalue");
        ASSERT_EQ_FLT(slarre_block2_lo(), w[2], 1.0e-5F, "slarre block2 lower eigenvalue");
        ASSERT_EQ_FLT(slarre_block2_hi(), w[3], 1.0e-5F, "slarre block2 upper eigenvalue");
        ASSERT_EQ_INT(1, iblock[0], "slarre block1 id lower");
        ASSERT_EQ_INT(1, iblock[1], "slarre block1 id upper");
        ASSERT_EQ_INT(2, iblock[2], "slarre block2 id lower");
        ASSERT_EQ_INT(2, iblock[3], "slarre block2 id upper");
        ASSERT_EQ_INT(1, indexw[0], "slarre block1 lower index");
        ASSERT_EQ_INT(2, indexw[1], "slarre block1 upper index");
        ASSERT_EQ_INT(1, indexw[2], "slarre block2 lower index");
        ASSERT_EQ_INT(2, indexw[3], "slarre block2 upper index");
        ASSERT_EQ_FLT(3.6055512F, wgap[0], 1.0e-5F, "slarre block1 forward gap");
        ASSERT_EQ_FLT(3.6055512F, wgap[1], 1.0e-5F, "slarre block1 terminal gap");
        ASSERT_EQ_FLT(1.4142135F, wgap[2], 1.0e-5F, "slarre block2 forward gap");
        ASSERT_EQ_FLT(1.4142135F, wgap[3], 1.0e-5F, "slarre block2 terminal gap");
        ASSERT_EQ_FLT(3.0F, gers[0], 1.0e-6F, "slarre Gershgorin lower 1");
        ASSERT_EQ_FLT(5.0F, gers[1], 1.0e-6F, "slarre Gershgorin upper 1");
        ASSERT_EQ_FLT(6.0F, gers[2], 1.0e-6F, "slarre Gershgorin lower 2");
        ASSERT_EQ_FLT(8.0F, gers[3], 1.0e-6F, "slarre Gershgorin upper 2");
        ASSERT_EQ_FLT(0.5F, gers[4], 1.0e-6F, "slarre Gershgorin lower 3");
        ASSERT_EQ_FLT(1.5F, gers[5], 1.0e-6F, "slarre Gershgorin upper 3");
        ASSERT_EQ_FLT(1.5F, gers[6], 1.0e-6F, "slarre Gershgorin lower 4");
        ASSERT_EQ_FLT(2.5F, gers[7], 1.0e-6F, "slarre Gershgorin upper 4");
        ASSERT_EQ_FLT(0.0F, e[1], 0.0F, "slarre zeroed split offdiagonal");
        ASSERT_EQ_FLT(0.0F, e2[1], 0.0F, "slarre zeroed split square");
    }
    TEST_CASE("Selects interval in block order");
    {
        char range = 'V';
        int n = 4;
        float vl = 1.0F;
        float vu = 5.0F;
        int il = 1;
        int iu = 1;
        float d[4];
        float e[4];
        float e2[4];
        float rtol1 = 1.0e-5F;
        float rtol2 = 1.0e-5F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wgap[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float gers[8] = {0.0F};
        float pivmin = 0.0F;
        float work[24] = {0.0F};
        int iwork[20] = {0};
        int info = -1;

        slarre_fill_split_matrix(d, e, e2);
        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre interval info");
        ASSERT_EQ_INT(2, m, "slarre interval count");
        ASSERT_EQ_FLT(slarre_block1_lo(), w[0], 1.0e-5F, "slarre interval first value");
        ASSERT_EQ_FLT(slarre_block2_hi(), w[1], 1.0e-5F, "slarre interval second value");
        ASSERT_EQ_INT(1, iblock[0], "slarre interval first block");
        ASSERT_EQ_INT(2, iblock[1], "slarre interval second block");
        ASSERT_EQ_INT(1, indexw[0], "slarre interval first index");
        ASSERT_EQ_INT(2, indexw[1], "slarre interval second index");
    }
    TEST_CASE("Selects global indices and preserves block order");
    {
        char range = 'I';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float d[4];
        float e[4];
        float e2[4];
        float rtol1 = 1.0e-5F;
        float rtol2 = 1.0e-5F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wgap[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float gers[8] = {0.0F};
        float pivmin = 0.0F;
        float work[24] = {0.0F};
        int iwork[20] = {0};
        int info = -1;

        slarre_fill_split_matrix(d, e, e2);
        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre index info");
        ASSERT_EQ_INT(2, m, "slarre index count");
        ASSERT_EQ_FLT(slarre_block1_lo(), w[0], 1.0e-5F, "slarre index first value");
        ASSERT_EQ_FLT(slarre_block2_hi(), w[1], 1.0e-5F, "slarre index second value");
        ASSERT_EQ_INT(1, iblock[0], "slarre index first block");
        ASSERT_EQ_INT(2, iblock[1], "slarre index second block");
        ASSERT_EQ_INT(1, indexw[0], "slarre index first local index");
        ASSERT_EQ_INT(2, indexw[1], "slarre index second local index");
    }
    TEST_CASE("Quick returns on empty matrix");
    {
        char range = 'A';
        int n = 0;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float spltol = 0.0F;
        int nsplit = -1;
        int isplit[1] = {0};
        int m = -1;
        float w[1] = {0.0F};
        float werr[1] = {0.0F};
        float wgap[1] = {0.0F};
        int iblock[1] = {0};
        int indexw[1] = {0};
        float gers[2] = {0.0F, 0.0F};
        float pivmin = -1.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre empty info");
        ASSERT_EQ_INT(0, m, "slarre empty count");
        ASSERT_EQ_INT(0, nsplit, "slarre empty split count");
        ASSERT_EQ_FLT(0.0F, pivmin, 0.0F, "slarre empty pivmin");
    }
}

int main(void) {
    srand(42);
    test_slarre_basic();
    print_test_summary("slarre_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
