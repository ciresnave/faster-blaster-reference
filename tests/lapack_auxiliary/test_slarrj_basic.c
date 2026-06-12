/* Test for slarrj_ */
#include "../test_common.h"

extern void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast, float *rtol, int *offset, float *w,
                    float *werr, float *work, int *iwork, float *pivmin, float *spdiam, int *info);

static float slarrj_eigen_lo(void) {
    return 1.6972244F;
}

static float slarrj_eigen_hi(void) {
    return 5.3027759F;
}

static void test_slarrj_basic(void) {
    TEST_SUITE("slarrj_ basic");
    TEST_CASE("Quick returns on empty matrix");
    {
        int n = 0;
        float d[1] = {0.0F};
        float e2[1] = {0.0F};
        int ifirst = 1;
        int ilast = 0;
        float rtol = 1.0e-5F;
        int offset = 0;
        float w[1] = {3.0F};
        float werr[1] = {1.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        float pivmin = 1.0e-6F;
        float spdiam = 1.0F;
        int info = -1;

        slarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &pivmin, &spdiam, &info);

        ASSERT_EQ_INT(0, info, "slarrj empty info");
        ASSERT_EQ_FLT(3.0F, w[0], 0.0F, "slarrj empty leaves eigenvalue estimate");
        ASSERT_EQ_FLT(1.0F, werr[0], 0.0F, "slarrj empty leaves error estimate");
    }
    TEST_CASE("Refines coupled 2x2 eigenvalue intervals");
    {
        int n = 2;
        float d[2] = {2.0F, 5.0F};
        float e2[2] = {1.0F, 0.0F};
        int ifirst = 1;
        int ilast = 2;
        float rtol = 1.0e-6F;
        int offset = 0;
        float w[2] = {1.9F, 5.1F};
        float werr[2] = {0.5F, 0.5F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        float pivmin = 1.0e-6F;
        float spdiam = 5.0F;
        int info = -1;

        slarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &pivmin, &spdiam, &info);

        ASSERT_EQ_INT(0, info, "slarrj refinement info");
        ASSERT_EQ_FLT(slarrj_eigen_lo(), w[0], 1.0e-5F, "slarrj refined lower eigenvalue");
        ASSERT_EQ_FLT(slarrj_eigen_hi(), w[1], 1.0e-5F, "slarrj refined upper eigenvalue");
        ASSERT_TRUE(werr[0] < 0.5F, "slarrj shrank lower error bound");
        ASSERT_TRUE(werr[1] < 0.5F, "slarrj shrank upper error bound");
    }
    TEST_CASE("Honors offset when refining a subset");
    {
        int n = 4;
        float d[4] = {1.0F, 2.0F, 4.0F, 7.0F};
        float e2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ifirst = 2;
        int ilast = 3;
        float rtol = 1.0e-6F;
        int offset = 1;
        float w[3] = {2.3F, 4.4F, 99.0F};
        float werr[3] = {0.5F, 0.6F, 1.0F};
        float work[8] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        float pivmin = 1.0e-6F;
        float spdiam = 6.0F;
        int info = -1;

        slarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &pivmin, &spdiam, &info);

        ASSERT_EQ_INT(0, info, "slarrj subset info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0e-5F, "slarrj subset first value");
        ASSERT_EQ_FLT(4.0F, w[1], 1.0e-5F, "slarrj subset second value");
        ASSERT_EQ_FLT(99.0F, w[2], 0.0F, "slarrj leaves values outside subset alone");
    }
}

int main(void) {
    srand(42);
    test_slarrj_basic();
    print_test_summary("slarrj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
