/* Test for slarrf_ */
#include "../test_common.h"

extern void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap, float *werr,
                    float *spdiam, float *clgapl, float *clgapr, float *pivmin, float *sigma, float *dplus,
                    float *lplus, float *work, int *info);

static void slarrf_fill_case(float *d, float *l, float *ld) {
    d[0] = 4.0F;
    d[1] = 7.0F;
    d[2] = 10.0F;
    l[0] = 0.25F;
    l[1] = 0.5F;
    l[2] = 0.0F;
    ld[0] = 1.0F;
    ld[1] = 3.5F;
    ld[2] = 0.0F;
}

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
        float clgapl = 0.0F;
        float clgapr = 0.0F;
        float pivmin = 0.0F;
        float sigma = 0.0F;
        float dplus[1] = {0.0F};
        float lplus[1] = {0.0F};
        float work[1] = {0.0F};

        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgapl, &clgapr, &pivmin, &sigma, dplus, lplus,
                work, &info);

        ASSERT_EQ_INT(-1, info, "slarrf negative n info");
    }
    TEST_CASE("Chooses the left shift when the left gap is larger");
    {
        int n = 3;
        int clstrt = 2;
        int clend = 3;
        int info = -1;
        float d[3];
        float l[3];
        float ld[3];
        float w[3] = {1.0F, 4.0F, 4.3F};
        float wgap[3] = {3.0F, 0.3F, 0.0F};
        float werr[3] = {0.1F, 0.05F, 0.05F};
        float spdiam = 9.0F;
        float clgapl = 2.0F;
        float clgapr = 0.25F;
        float pivmin = 0.1F;
        float sigma = 0.0F;
        float dplus[3] = {0.0F, 0.0F, 0.0F};
        float lplus[3] = {0.0F, 0.0F, 0.0F};
        float work[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

        slarrf_fill_case(d, l, ld);
        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgapl, &clgapr, &pivmin, &sigma, dplus, lplus,
                work, &info);

        ASSERT_EQ_INT(0, info, "slarrf left shift info");
        ASSERT_EQ_FLT(3.45F, sigma, 1.0e-6F, "slarrf left sigma");
        ASSERT_EQ_FLT(0.55F, dplus[0], 1.0e-6F, "slarrf left first pivot");
        ASSERT_EQ_FLT(1.7318182F, dplus[1], 1.0e-5F, "slarrf left second pivot");
        ASSERT_EQ_FLT(-0.5235605F, dplus[2], 1.0e-4F, "slarrf left third pivot");
        ASSERT_EQ_FLT(1.8181819F, lplus[0], 1.0e-5F, "slarrf left first multiplier");
        ASSERT_EQ_FLT(2.0210021F, lplus[1], 1.0e-5F, "slarrf left second multiplier");
        ASSERT_EQ_FLT(2.0F, wgap[1], 0.0F, "slarrf preserves left cluster gap");
        ASSERT_EQ_FLT(0.1F, pivmin, 0.0F, "slarrf does not overwrite pivmin");
        ASSERT_EQ_FLT(3.45F, work[0], 1.0e-6F, "slarrf work stores sigma");
    }
    TEST_CASE("Chooses the right shift when the right gap is larger");
    {
        int n = 3;
        int clstrt = 1;
        int clend = 2;
        int info = -1;
        float d[3];
        float l[3];
        float ld[3];
        float w[3] = {2.0F, 2.2F, 6.0F};
        float wgap[3] = {0.2F, 3.0F, 0.0F};
        float werr[3] = {0.1F, 0.1F, 0.05F};
        float spdiam = 8.0F;
        float clgapl = 0.0F;
        float clgapr = 2.0F;
        float pivmin = 0.05F;
        float sigma = 0.0F;
        float dplus[3] = {0.0F, 0.0F, 0.0F};
        float lplus[3] = {0.0F, 0.0F, 0.0F};
        float work[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

        slarrf_fill_case(d, l, ld);
        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgapl, &clgapr, &pivmin, &sigma, dplus, lplus,
                work, &info);

        ASSERT_EQ_INT(0, info, "slarrf right shift info");
        ASSERT_EQ_FLT(2.8F, sigma, 1.0e-6F, "slarrf right sigma");
        ASSERT_EQ_FLT(1.2F, dplus[0], 1.0e-6F, "slarrf right first pivot");
        ASSERT_EQ_FLT(3.3666668F, dplus[1], 1.0e-5F, "slarrf right second pivot");
        ASSERT_EQ_FLT(3.5613861F, dplus[2], 1.0e-5F, "slarrf right third pivot");
        ASSERT_EQ_FLT(0.8333333F, lplus[0], 1.0e-5F, "slarrf right first multiplier");
        ASSERT_EQ_FLT(1.039604F, lplus[1], 1.0e-5F, "slarrf right second multiplier");
        ASSERT_EQ_FLT(2.0F, wgap[1], 0.0F, "slarrf preserves right cluster gap");
        ASSERT_EQ_FLT(0.05F, pivmin, 0.0F, "slarrf right pivmin unchanged");
        ASSERT_EQ_FLT(2.8F, work[0], 1.0e-6F, "slarrf right work stores sigma");
    }
}

int main(void) {
    srand(42);
    test_slarrf_basic();
    print_test_summary("slarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
