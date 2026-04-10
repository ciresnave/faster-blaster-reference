/* Test for slarre_ */
#include "../test_common.h"

extern void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                    float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w, float *werr,
                    float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork,
                    int *info);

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
    TEST_CASE("Selects values by interval");
    {
        char range = 'V';
        int n = 4;
        float vl = 1.5F;
        float vu = 3.5F;
        int il = 1;
        int iu = 1;
        float d[4] = {1.0F, 2.0F, 3.0F, 5.0F};
        float e[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float e2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[1] = {0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wgap[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float gers[8] = {0.0F};
        float pivmin = 0.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre interval info");
        ASSERT_EQ_INT(2, m, "slarre interval count");
        ASSERT_EQ_FLT(2.0F, w[0], 0.0F, "slarre first selected value");
        ASSERT_EQ_FLT(3.0F, w[1], 0.0F, "slarre second selected value");
        ASSERT_EQ_INT(1, nsplit, "slarre nsplit");
    }
}

int main(void) {
    srand(42);
    test_slarre_basic();
    print_test_summary("slarre_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
