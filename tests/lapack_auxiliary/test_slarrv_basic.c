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
    TEST_CASE("Builds orthonormal eigenvectors for a coupled 2x2 block");
    {
        int n = 2;
        float vl = 1.0F;
        float vu = 6.0F;
        float d[2] = {2.0F, 4.5F};
        float l[2] = {0.5F, 0.0F};
        float pivmin = 1.0e-6F;
        int isplit[1] = {2};
        int m = 2;
        int dol = 1;
        int dou = 2;
        float minrgp = 0.25F;
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float w[2] = {1.6F, 5.4F};
        float werr[2] = {0.2F, 0.2F};
        float wgap[2] = {0.0F, 0.0F};
        int iblock[2] = {1, 1};
        int indexw[2] = {1, 2};
        float gers[4] = {1.0F, 3.0F, 4.0F, 6.0F};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 2;
        int isuppz[4] = {0, 0, 0, 0};
        float work[24] = {0.0F};
        int iwork[14] = {0};
        int info = -1;
        float norm0;
        float norm1;
        float dot01;
        float residual0_row0;
        float residual0_row1;
        float residual1_row0;
        float residual1_row1;

        slarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        norm0 = z[0] * z[0] + z[1] * z[1];
        norm1 = z[2] * z[2] + z[3] * z[3];
        dot01 = z[0] * z[2] + z[1] * z[3];
        residual0_row0 = 2.0F * z[0] + z[1] - w[0] * z[0];
        residual0_row1 = z[0] + 5.0F * z[1] - w[0] * z[1];
        residual1_row0 = 2.0F * z[2] + z[3] - w[1] * z[2];
        residual1_row1 = z[2] + 5.0F * z[3] - w[1] * z[3];

        ASSERT_EQ_INT(0, info, "slarrv coupled info");
        ASSERT_EQ_FLT(1.6972244F, w[0], 1.0e-5F, "slarrv first eigenvalue");
        ASSERT_EQ_FLT(5.3027759F, w[1], 1.0e-5F, "slarrv second eigenvalue");
        ASSERT_EQ_FLT(1.0F, norm0, 1.0e-4F, "slarrv first vector norm");
        ASSERT_EQ_FLT(1.0F, norm1, 1.0e-4F, "slarrv second vector norm");
        ASSERT_EQ_FLT(0.0F, dot01, 1.0e-4F, "slarrv orthogonality");
        ASSERT_EQ_FLT(0.0F, residual0_row0, 1.0e-4F, "slarrv first residual row0");
        ASSERT_EQ_FLT(0.0F, residual0_row1, 1.0e-4F, "slarrv first residual row1");
        ASSERT_EQ_FLT(0.0F, residual1_row0, 1.0e-4F, "slarrv second residual row0");
        ASSERT_EQ_FLT(0.0F, residual1_row1, 1.0e-4F, "slarrv second residual row1");
        ASSERT_EQ_INT(1, isuppz[0], "slarrv first support lower");
        ASSERT_EQ_INT(2, isuppz[1], "slarrv first support upper");
        ASSERT_EQ_INT(1, isuppz[2], "slarrv second support lower");
        ASSERT_EQ_INT(2, isuppz[3], "slarrv second support upper");
        ASSERT_TRUE(wgap[0] > 3.0F, "slarrv updates first gap");
    }
    TEST_CASE("Honors DOL/DOU within split blocks");
    {
        int n = 3;
        float vl = 0.5F;
        float vu = 6.0F;
        float d[3] = {1.0F, 2.0F, 4.5F};
        float l[3] = {0.0F, 0.5F, 0.0F};
        float pivmin = 1.0e-6F;
        int isplit[2] = {1, 3};
        int m = 2;
        int dol = 2;
        int dou = 2;
        float minrgp = 0.25F;
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float w[2] = {1.0F, 5.4F};
        float werr[2] = {0.0F, 0.1F};
        float wgap[2] = {0.0F, 0.0F};
        int iblock[2] = {1, 2};
        int indexw[2] = {1, 2};
        float gers[6] = {1.0F, 1.0F, 1.0F, 3.0F, 4.0F, 6.0F};
        float z[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 3;
        int isuppz[4] = {0, 0, 0, 0};
        float work[36] = {0.0F};
        int iwork[21] = {0};
        int info = -1;
        float residual_row0;
        float residual_row1;
        float residual_row2;

        slarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        residual_row0 = 1.0F * z[3] - w[1] * z[3];
        residual_row1 = 2.0F * z[4] + z[5] - w[1] * z[4];
        residual_row2 = z[4] + 5.0F * z[5] - w[1] * z[5];

        ASSERT_EQ_INT(0, info, "slarrv split info");
        ASSERT_EQ_FLT(0.0F, z[0], 0.0F, "slarrv leaves first column row0 zero");
        ASSERT_EQ_FLT(0.0F, z[1], 0.0F, "slarrv leaves first column row1 zero");
        ASSERT_EQ_FLT(0.0F, z[2], 0.0F, "slarrv leaves first column row2 zero");
        ASSERT_EQ_FLT(0.0F, z[3], 1.0e-6F, "slarrv split vector row0");
        ASSERT_EQ_FLT(5.3027759F, w[1], 1.0e-5F, "slarrv split eigenvalue");
        ASSERT_EQ_FLT(0.0F, residual_row0, 1.0e-5F, "slarrv split residual row0");
        ASSERT_EQ_FLT(0.0F, residual_row1, 1.0e-4F, "slarrv split residual row1");
        ASSERT_EQ_FLT(0.0F, residual_row2, 1.0e-4F, "slarrv split residual row2");
        ASSERT_EQ_INT(0, isuppz[0], "slarrv unselected support lower");
        ASSERT_EQ_INT(0, isuppz[1], "slarrv unselected support upper");
        ASSERT_EQ_INT(2, isuppz[2], "slarrv split support lower");
        ASSERT_EQ_INT(3, isuppz[3], "slarrv split support upper");
    }
}

int main(void) {
    srand(42);
    test_slarrv_basic();
    print_test_summary("slarrv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
