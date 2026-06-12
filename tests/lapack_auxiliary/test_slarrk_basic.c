/* Test for slarrk_ */
#include "../test_common.h"

extern void slarrk_(int *n, int *iw, float *gl, float *gu, float *d, float *e2, float *pivmin, float *reltol, float *w,
                    float *werr, int *info);

static float slarrk_eigen_lo(void) {
    return 1.6972244F;
}

static float slarrk_eigen_hi(void) {
    return 5.3027759F;
}

static void test_slarrk_basic(void) {
    TEST_SUITE("slarrk_ basic");
    TEST_CASE("Quick returns for empty input");
    {
        int n = 0;
        int iw = 1;
        float gl = 0.0F;
        float gu = 0.0F;
        float d[1] = {0.0F};
        float e2[1] = {0.0F};
        float pivmin = 1.0e-6F;
        float reltol = 1.0e-6F;
        float w = 7.0F;
        float werr = 9.0F;
        int info = -1;

        slarrk_(&n, &iw, &gl, &gu, d, e2, &pivmin, &reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "slarrk empty info");
        ASSERT_EQ_FLT(7.0F, w, 0.0F, "slarrk leaves eigenvalue untouched on quick return");
        ASSERT_EQ_FLT(9.0F, werr, 0.0F, "slarrk leaves error untouched on quick return");
    }
    TEST_CASE("Refines the lower eigenvalue of a coupled 2x2 tridiagonal");
    {
        int n = 2;
        int iw = 1;
        float gl = 1.0F;
        float gu = 2.4F;
        float d[2] = {2.0F, 5.0F};
        float e2[2] = {1.0F, 0.0F};
        float pivmin = 1.0e-6F;
        float reltol = 1.0e-6F;
        float w = 0.0F;
        float werr = 0.0F;
        int info = -1;

        slarrk_(&n, &iw, &gl, &gu, d, e2, &pivmin, &reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "slarrk lower eigenvalue info");
        ASSERT_EQ_FLT(slarrk_eigen_lo(), w, 1.0e-5F, "slarrk lower eigenvalue");
        ASSERT_TRUE(werr > 0.0F, "slarrk lower error bound positive");
    }
    TEST_CASE("Refines the upper eigenvalue of a coupled 2x2 tridiagonal");
    {
        int n = 2;
        int iw = 2;
        float gl = 4.7F;
        float gu = 5.6F;
        float d[2] = {2.0F, 5.0F};
        float e2[2] = {1.0F, 0.0F};
        float pivmin = 1.0e-6F;
        float reltol = 1.0e-6F;
        float w = 0.0F;
        float werr = 0.0F;
        int info = -1;

        slarrk_(&n, &iw, &gl, &gu, d, e2, &pivmin, &reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "slarrk upper eigenvalue info");
        ASSERT_EQ_FLT(slarrk_eigen_hi(), w, 1.0e-5F, "slarrk upper eigenvalue");
        ASSERT_TRUE(werr > 0.0F, "slarrk upper error bound positive");
    }
}

int main(void) {
    srand(42);
    test_slarrk_basic();
    print_test_summary("slarrk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
