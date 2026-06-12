/* Test for slarrb_ */
#include "../test_common.h"

extern void slarrb_(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset,
                    float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                    int *twist, int *info);

static float slarrb_small_eigenvalue(void) {
    return 0.5F * (3.0F - sqrtf(5.0F));
}

static float slarrb_large_eigenvalue(void) {
    return 0.5F * (3.0F + sqrtf(5.0F));
}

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

        ASSERT_EQ_INT(info, 0, "slarrb quick return info");
    }

    TEST_CASE("Refines both eigenvalues of a coupled 2x2 factorization");
    {
        int n = 2;
        float d[2] = {1.0F, 1.0F};
        float lld[1] = {1.0F};
        int ifirst = 1;
        int ilast = 2;
        float rtol1 = 1.0e-6F;
        float rtol2 = 1.0e-6F;
        int offset = 0;
        float w[2] = {0.45F, 2.55F};
        float wgap[2] = {2.0F, 2.0F};
        float werr[2] = {0.35F, 0.35F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        float pivmin = 1.0e-5F;
        float spdiam = 3.0F;
        int twist = 1;
        int info = -1;
        float lambda_small = slarrb_small_eigenvalue();
        float lambda_large = slarrb_large_eigenvalue();

        slarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(info, 0, "slarrb coupled refine info");
        ASSERT_EQ_FLT(w[0], lambda_small, 1.0e-4F, "slarrb smallest eigenvalue");
        ASSERT_EQ_FLT(w[1], lambda_large, 1.0e-4F, "slarrb largest eigenvalue");
        ASSERT_TRUE(werr[0] < 0.35F, "slarrb reduced smallest eigenvalue error");
        ASSERT_TRUE(werr[1] < 0.35F, "slarrb reduced largest eigenvalue error");
        ASSERT_TRUE(wgap[0] > 1.0F, "slarrb updated eigenvalue gap");
        ASSERT_EQ_INT(twist, 1, "slarrb preserves twist input");
    }

    TEST_CASE("Refines subset interval with nonzero offset");
    {
        int n = 2;
        float d[2] = {1.0F, 1.0F};
        float lld[1] = {1.0F};
        int ifirst = 2;
        int ilast = 2;
        float rtol1 = 1.0e-6F;
        float rtol2 = 1.0e-6F;
        int offset = 1;
        float w[1] = {2.55F};
        float wgap[1] = {2.0F};
        float werr[1] = {0.40F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        float pivmin = 1.0e-5F;
        float spdiam = 3.0F;
        int twist = 2;
        int info = -1;
        float lambda_large = slarrb_large_eigenvalue();

        slarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(info, 0, "slarrb offset refine info");
        ASSERT_EQ_FLT(w[0], lambda_large, 1.0e-4F, "slarrb offset eigenvalue");
        ASSERT_TRUE(werr[0] < 0.40F, "slarrb offset reduced eigenvalue error");
        ASSERT_EQ_INT(twist, 2, "slarrb preserves offset twist input");
    }
}

int main(void) {
    srand(42);
    test_slarrb_basic();
    print_test_summary("slarrb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
