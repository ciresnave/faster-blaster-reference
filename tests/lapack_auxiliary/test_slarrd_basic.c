/* Test for slarrd_ */
#include "../test_common.h"
#include <math.h>

extern void slarrd_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, float *gers, const float *reltol, const float *d, const float *e, const float *e2,
                    const float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wl, float *wu,
                    int *iblock, int *indexw, float *work, int *iwork, int *info);

static float slarrd_block1_small(void) {
    return 0.5F * (11.0F - sqrtf(13.0F));
}

static float slarrd_block2_large(void) {
    return 0.5F * (3.0F + sqrtf(2.0F));
}

static void test_slarrd_basic(void) {
    TEST_SUITE("slarrd_ basic");
    TEST_CASE("Rejects invalid range selector");
    {
        char range = 'X';
        char order = 'E';
        int n = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float gers[6] = {0.0F};
        float reltol = 1.0e-5F;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float e[3] = {0.1F, 0.1F, 0.0F};
        float e2[3] = {0.01F, 0.01F, 0.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[3] = {0, 0, 0};
        int m = 0;
        float w[3] = {0.0F};
        float werr[3] = {0.0F};
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[3] = {0, 0, 0};
        int indexw[3] = {0, 0, 0};
        float work[12] = {0.0F};
        int iwork[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "slarrd invalid range info");
    }
    TEST_CASE("Rejects invalid upper index");
    {
        char range = 'I';
        char order = 'E';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 5;
        float gers[8] = {0.0F};
        float reltol = 1.0e-5F;
        float d[4] = {4.0F, 7.0F, 1.0F, 2.0F};
        float e[4] = {1.0F, 0.0F, 0.5F, 0.0F};
        float e2[4] = {1.0F, 0.0F, 0.25F, 0.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float work[16] = {0.0F};
        int iwork[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(-7, info, "slarrd invalid iu info");
    }
    TEST_CASE("Selects coupled split-block eigenvalues by interval");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        float vl = 1.0F;
        float vu = 5.0F;
        int il = 0;
        int iu = 0;
        float gers[8] = {0.0F};
        float reltol = 1.0e-5F;
        float d[4] = {4.0F, 7.0F, 1.0F, 2.0F};
        float e[4] = {1.0F, 0.0F, 0.5F, 0.0F};
        float e2[4] = {1.0F, 0.0F, 0.25F, 0.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float work[16] = {0.0F};
        int iwork[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = -1;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd interval info");
        ASSERT_EQ_INT(2, nsplit, "slarrd interval nsplit");
        ASSERT_EQ_INT(2, isplit[0], "slarrd interval isplit[0]");
        ASSERT_EQ_INT(4, isplit[1], "slarrd interval isplit[1]");
        ASSERT_EQ_INT(2, m, "slarrd interval count");
        ASSERT_EQ_FLT(slarrd_block2_large(), w[0], 1.0e-4F, "slarrd interval first eigenvalue");
        ASSERT_EQ_FLT(slarrd_block1_small(), w[1], 1.0e-4F, "slarrd interval second eigenvalue");
        ASSERT_EQ_INT(2, iblock[0], "slarrd interval first block");
        ASSERT_EQ_INT(1, iblock[1], "slarrd interval second block");
        ASSERT_EQ_INT(2, indexw[0], "slarrd interval first index");
        ASSERT_EQ_INT(1, indexw[1], "slarrd interval second index");
        ASSERT_EQ_FLT(vl, wl, 0.0F, "slarrd interval wl");
        ASSERT_EQ_FLT(vu, wu, 0.0F, "slarrd interval wu");
        ASSERT_EQ_FLT(3.0F, gers[0], 0.0F, "slarrd gers[0]");
        ASSERT_EQ_FLT(5.0F, gers[1], 0.0F, "slarrd gers[1]");
        ASSERT_TRUE(werr[0] >= pivmin && werr[1] >= pivmin, "slarrd interval error bounds populated");
    }
    TEST_CASE("Selects global indices but preserves block order");
    {
        char range = 'I';
        char order = 'B';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float gers[8] = {0.0F};
        float reltol = 1.0e-5F;
        float d[4] = {4.0F, 7.0F, 1.0F, 2.0F};
        float e[4] = {1.0F, 0.0F, 0.5F, 0.0F};
        float e2[4] = {1.0F, 0.0F, 0.25F, 0.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float work[16] = {0.0F};
        int iwork[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int info = -1;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd index info");
        ASSERT_EQ_INT(2, m, "slarrd index count");
        ASSERT_EQ_FLT(slarrd_block1_small(), w[0], 1.0e-4F, "slarrd block-order first eigenvalue");
        ASSERT_EQ_FLT(slarrd_block2_large(), w[1], 1.0e-4F, "slarrd block-order second eigenvalue");
        ASSERT_EQ_INT(1, iblock[0], "slarrd block-order first block");
        ASSERT_EQ_INT(2, iblock[1], "slarrd block-order second block");
        ASSERT_EQ_INT(1, indexw[0], "slarrd block-order first index");
        ASSERT_EQ_INT(2, indexw[1], "slarrd block-order second index");
        ASSERT_TRUE(wl < slarrd_block2_large(), "slarrd index lower bound brackets wanted eigenvalues");
        ASSERT_TRUE(wu > slarrd_block1_small(), "slarrd index upper bound brackets wanted eigenvalues");
    }
    TEST_CASE("Quick return for empty matrix");
    {
        char range = 'I';
        char order = 'E';
        int n = 0;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 0;
        float reltol = 1.0e-5F;
        float pivmin = 1.0e-5F;
        int nsplit = -1;
        int m = -1;
        float wl = -1.0F;
        float wu = -1.0F;
        int info = -1;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, NULL, &reltol, NULL, NULL, NULL, &pivmin, &nsplit, NULL, &m,
                NULL, NULL, &wl, &wu, NULL, NULL, NULL, NULL, &info);

        ASSERT_EQ_INT(0, info, "slarrd empty info");
        ASSERT_EQ_INT(0, nsplit, "slarrd empty nsplit");
        ASSERT_EQ_INT(0, m, "slarrd empty count");
    }
}

int main(void) {
    srand(42);
    test_slarrd_basic();
    print_test_summary("slarrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
