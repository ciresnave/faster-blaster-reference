/* Test for slarrb_ */
#include "../test_common.h"

extern void slarrb_(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset,
                    float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                    int *twist, int *info);

static void test_slarrb_basic(void) {
    TEST_SUITE("slarrb_ basic");
    TEST_CASE("Quick return for empty matrix");
    {
        int n = 0;
        float d[1] = {0.0F};
        float lld[1] = {0.0F};
        int ifirst = 0;
        int ilast = 0;
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        int offset = 0;
        float w[1] = {0.0F};
        float wgap[1] = {0.0F};
        float werr[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        float pivmin = 0.0F;
        float spdiam = 0.0F;
        int twist = 0;
        int info = -1;

        slarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(0, info, "slarrb quick return info");
    }
    TEST_CASE("Refines single eigenvalue interval");
    {
        int n = 1;
        float d[1] = {2.0F};
        float lld[1] = {0.0F};
        int ifirst = 1;
        int ilast = 1;
        float rtol1 = 0.05F;
        float rtol2 = 0.05F;
        int offset = 0;
        float w[1] = {2.0F};
        float wgap[1] = {1.0F};
        float werr[1] = {0.5F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        float pivmin = 1.0e-5F;
        float spdiam = 1.0F;
        int twist = 99;
        int info = -1;

        slarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(0, info, "slarrb refine info");
        ASSERT_TRUE(w[0] > 1.9F && w[0] < 2.1F, "slarrb refined eigenvalue near diagonal");
        ASSERT_TRUE(werr[0] < 0.5F, "slarrb reduced eigenvalue error");
    }
}

int main(void) {
    srand(42);
    test_slarrb_basic();
    print_test_summary("slarrb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
