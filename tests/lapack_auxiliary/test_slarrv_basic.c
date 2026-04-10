/* Test for slarrv_ */
#include "../test_common.h"

extern void slarrv_(int *n, float *vl, float *vu, float *d, float *l, float *pivmin, int *isplit, int *m, int *dol,
                    int *dou, float *minrgp, float *rtol1, float *rtol2, float *w, float *werr, float *wgap,
                    int *iblock, int *indexw, float *gers, float *z, int *ldz, int *isuppz, float *work, int *iwork,
                    int *info);

static void test_slarrv_basic(void) {
    TEST_SUITE("slarrv_ basic");
    TEST_CASE("Rejects leading dimension smaller than n");
    {
        int n = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float l[3] = {0.0F, 0.0F, 0.0F};
        float pivmin = 1.0e-6F;
        int isplit[1] = {3};
        int m = 1;
        int dol = 1;
        int dou = 1;
        float minrgp = 0.0F;
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float w[1] = {1.0F};
        float werr[1] = {0.0F};
        float wgap[1] = {0.0F};
        int iblock[1] = {1};
        int indexw[1] = {1};
        float gers[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float z[2] = {0.0F, 0.0F};
        int ldz = 2;
        int isuppz[2] = {0, 0};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        slarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        ASSERT_EQ_INT(-21, info, "slarrv invalid ldz info");
    }
    TEST_CASE("Builds canonical eigenvectors for requested indices");
    {
        int n = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float l[3] = {0.0F, 0.0F, 0.0F};
        float pivmin = 1.0e-6F;
        int isplit[1] = {3};
        int m = 2;
        int dol = 1;
        int dou = 2;
        float minrgp = 0.0F;
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float w[2] = {1.0F, 3.0F};
        float werr[2] = {0.0F, 0.0F};
        float wgap[2] = {0.0F, 0.25F};
        int iblock[2] = {0, 1};
        int indexw[2] = {1, 3};
        float gers[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float z[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 3;
        int isuppz[4] = {0, 0, 0, 0};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        slarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrv canonical info");
        ASSERT_EQ_FLT(1.0F, z[0], 0.0F, "slarrv first basis entry");
        ASSERT_EQ_FLT(1.0F, z[5], 0.0F, "slarrv second basis entry");
        ASSERT_EQ_INT(1, isuppz[0], "slarrv first support lower");
        ASSERT_EQ_INT(1, isuppz[1], "slarrv first support upper");
        ASSERT_EQ_INT(3, isuppz[2], "slarrv second support lower");
        ASSERT_EQ_INT(3, isuppz[3], "slarrv second support upper");
        ASSERT_EQ_INT(1, iblock[0], "slarrv default block assignment");
        ASSERT_EQ_FLT(1.0e-6F, minrgp, 0.0F, "slarrv minrgp tracks pivmin");
    }
}

int main(void) {
    srand(42);
    test_slarrv_basic();
    print_test_summary("slarrv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
