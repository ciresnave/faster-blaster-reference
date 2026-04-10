/* Test for slarrd_ */
#include "../test_common.h"

extern void slarrd_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, float *gers, const float *reltol, const float *d, const float *e, const float *e2,
                    const float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wl, float *wu,
                    int *iblock, int *indexw, float *work, int *iwork, int *info);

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
        float work[3] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int info = 0;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(-1, info, "slarrd invalid range info");
    }
    TEST_CASE("Selects values by index range");
    {
        char range = 'I';
        char order = 'B';
        int n = 4;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float gers[8] = {0.0F};
        float reltol = 1.0e-4F;
        float d[4] = {1.0F, 2.0F, 4.0F, 7.0F};
        float e[4] = {0.2F, 0.1F, 0.3F, 0.0F};
        float e2[4] = {0.04F, 0.01F, 0.09F, 0.0F};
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
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd index info");
        ASSERT_EQ_INT(2, m, "slarrd index count");
        ASSERT_EQ_INT(1, nsplit, "slarrd index nsplit");
        ASSERT_EQ_INT(4, isplit[0], "slarrd index isplit[0]");
        ASSERT_EQ_FLT(2.0F, w[0], 0.0F, "slarrd index w[0]");
        ASSERT_EQ_FLT(4.0F, w[1], 0.0F, "slarrd index w[1]");
        ASSERT_EQ_INT(2, indexw[0], "slarrd index indexw[0]");
        ASSERT_EQ_INT(3, indexw[1], "slarrd index indexw[1]");
        ASSERT_EQ_INT(1, iblock[0], "slarrd index iblock[0]");
        ASSERT_EQ_FLT(2.0F, wl, 0.0F, "slarrd index wl");
        ASSERT_EQ_FLT(4.0F, wu, 0.0F, "slarrd index wu");
        ASSERT_TRUE(gers[0] < d[0] && gers[1] > d[0], "slarrd gershgorin bounds filled");
    }
    TEST_CASE("Selects values by interval");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        float vl = 1.5F;
        float vu = 4.5F;
        int il = 0;
        int iu = 0;
        float gers[8] = {0.0F};
        float reltol = 1.0e-4F;
        float d[4] = {1.0F, 2.0F, 4.0F, 7.0F};
        float e[4] = {0.2F, 0.1F, 0.3F, 0.0F};
        float e2[4] = {0.04F, 0.01F, 0.09F, 0.0F};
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
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd interval info");
        ASSERT_EQ_INT(2, m, "slarrd interval count");
        ASSERT_EQ_FLT(2.0F, w[0], 0.0F, "slarrd interval w[0]");
        ASSERT_EQ_FLT(4.0F, w[1], 0.0F, "slarrd interval w[1]");
        ASSERT_EQ_FLT(2.0F, wl, 0.0F, "slarrd interval wl");
        ASSERT_EQ_FLT(4.0F, wu, 0.0F, "slarrd interval wu");
    }
}

int main(void) {
    srand(42);
    test_slarrd_basic();
    print_test_summary("slarrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
