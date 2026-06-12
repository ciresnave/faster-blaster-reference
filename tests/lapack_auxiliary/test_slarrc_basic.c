/* Test for slarrc_ */
#include "../test_common.h"

extern void slarrc_(const char *jobt, const int *n, const float *vl, const float *vu, const float *d, const float *e,
                    const float *pivmin, int *eigcnt, int *lcnt, int *rcnt, int *info);

static void test_slarrc_basic(void) {
    TEST_SUITE("slarrc_ basic");

    TEST_CASE("Counts tridiagonal eigenvalues with nonzero off-diagonal terms");
    {
        char jobt = 'T';
        int n = 2;
        float vl = -0.5F;
        float vu = 0.5F;
        float d[2] = {1.0F, 1.0F};
        float e[2] = {1.0F, 0.0F};
        float pivmin = 1.0e-5F;
        int eigcnt = -1;
        int lcnt = -1;
        int rcnt = -1;
        int info = 0;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &eigcnt, &lcnt, &rcnt, &info);

        ASSERT_EQ_INT(info, 0, "slarrc tridiagonal info");
        ASSERT_EQ_INT(lcnt, 0, "slarrc tridiagonal left count");
        ASSERT_EQ_INT(rcnt, 1, "slarrc tridiagonal right count");
        ASSERT_EQ_INT(eigcnt, 1, "slarrc tridiagonal interval count");
    }

    TEST_CASE("Counts LDL^T eigenvalues in interval");
    {
        char jobt = 'L';
        int n = 2;
        float vl = 1.25F;
        float vu = 2.25F;
        float d[2] = {2.0F, 3.0F};
        float e[2] = {0.5F, 0.0F};
        float pivmin = 1.0e-5F;
        int eigcnt = 0;
        int lcnt = 0;
        int rcnt = 0;
        int info = -1;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &eigcnt, &lcnt, &rcnt, &info);

        ASSERT_EQ_INT(info, 0, "slarrc LDL info");
        ASSERT_EQ_INT(lcnt, 0, "slarrc LDL left count");
        ASSERT_EQ_INT(rcnt, 1, "slarrc LDL right count");
        ASSERT_EQ_INT(eigcnt, 1, "slarrc LDL interval count");
    }

    TEST_CASE("Quick return with n=0 leaves zero counts");
    {
        char jobt = 'T';
        int n = 0;
        float vl = 0.0F;
        float vu = 1.0F;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float pivmin = 1.0e-5F;
        int eigcnt = 7;
        int lcnt = 8;
        int rcnt = 9;
        int info = -1;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &eigcnt, &lcnt, &rcnt, &info);

        ASSERT_EQ_INT(info, 0, "slarrc quick return info");
        ASSERT_EQ_INT(eigcnt, 0, "slarrc quick return eigcnt");
        ASSERT_EQ_INT(lcnt, 0, "slarrc quick return lcnt");
        ASSERT_EQ_INT(rcnt, 0, "slarrc quick return rcnt");
    }
}

int main(void) {
    srand(42);
    test_slarrc_basic();
    print_test_summary("slarrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
