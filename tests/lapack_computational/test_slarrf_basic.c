/* Test for slarrf_ */
#include "../test_common.h"

extern void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap, float *werr,
                    float *spdiam, float *clgap, float *pivmin, float *sigma, float *dplus, float *lplus, float *work,
                    int *info);

static void test_slarrf_basic(void) {
    TEST_SUITE("slarrf_ basic");
    TEST_CASE("Rejects negative sizes");
    {
        int n = -1;
        int clstrt = 1;
        int clend = 1;
        int info = 0;
        float d[1] = {0.0F};
        float l[1] = {0.0F};
        float ld[1] = {0.0F};
        float w[1] = {0.0F};
        float wgap[1] = {0.0F};
        float werr[1] = {0.0F};
        float spdiam = 0.0F;
        float clgap = 0.0F;
        float pivmin = 0.0F;
        float sigma = 0.0F;
        float dplus[1] = {0.0F};
        float lplus[1] = {0.0F};
        float work[1] = {0.0F};

        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work,
                &info);

        ASSERT_EQ_INT(-1, info, "slarrf negative n info");
    }
    TEST_CASE("Copies and shifts the selected cluster");
    {
        int n = 3;
        int clstrt = 2;
        int clend = 3;
        int info = -1;
        float d[3] = {4.0F, 7.0F, 10.0F};
        float l[3] = {1.0F, 2.0F, 3.0F};
        float ld[3] = {0.5F, 0.25F, 0.125F};
        float w[3] = {4.0F, 6.5F, 9.5F};
        float wgap[3] = {0.0F, 0.0F, 0.0F};
        float werr[3] = {0.0F, 0.0F, 0.0F};
        float spdiam = 8.0F;
        float clgap = 0.75F;
        float pivmin = 0.0F;
        float sigma = 0.0F;
        float dplus[3] = {0.0F, 0.0F, 0.0F};
        float lplus[3] = {0.0F, 0.0F, 0.0F};
        float work[1] = {0.0F};

        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work,
                &info);

        ASSERT_EQ_INT(0, info, "slarrf shift info");
        ASSERT_EQ_FLT(6.5F, sigma, 0.0F, "slarrf sigma uses cluster start eigenvalue");
        ASSERT_EQ_FLT(4.0F, dplus[0], 0.0F, "slarrf keeps values before cluster");
        ASSERT_EQ_FLT(0.5F, dplus[1], 0.0F, "slarrf shifts first cluster value");
        ASSERT_EQ_FLT(3.5F, dplus[2], 0.0F, "slarrf shifts second cluster value");
        ASSERT_EQ_FLT(2.0F, lplus[1], 0.0F, "slarrf copies l entries");
        ASSERT_EQ_FLT(0.125F, pivmin, 0.0F, "slarrf pivmin from ld");
        ASSERT_EQ_FLT(0.75F, wgap[1], 0.0F, "slarrf stores cluster gap");
    }
}

int main(void) {
    srand(42);
    test_slarrf_basic();
    print_test_summary("slarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
