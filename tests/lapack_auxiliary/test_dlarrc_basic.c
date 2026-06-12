/* Test for dlarrc_ */
#include "../test_common.h"

extern void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                    const double *e, const double *pivmin, int *eigcnt, int *lcnt, int *rcnt, int *info);

static void test_dlarrc_basic(void) {
    TEST_SUITE("dlarrc_ basic");

    TEST_CASE("Counts tridiagonal eigenvalues with nonzero off-diagonal terms");
    {
        char jobt = 'T';
        int n = 2;
        double vl = -0.5;
        double vu = 0.5;
        double d[2] = {1.0, 1.0};
        double e[2] = {1.0, 0.0};
        double pivmin = 1.0e-12;
        int eigcnt = -1;
        int lcnt = -1;
        int rcnt = -1;
        int info = 0;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &eigcnt, &lcnt, &rcnt, &info);

        ASSERT_EQ_INT(info, 0, "dlarrc tridiagonal info");
        ASSERT_EQ_INT(lcnt, 0, "dlarrc tridiagonal left count");
        ASSERT_EQ_INT(rcnt, 1, "dlarrc tridiagonal right count");
        ASSERT_EQ_INT(eigcnt, 1, "dlarrc tridiagonal interval count");
    }

    TEST_CASE("Counts LDL^T eigenvalues in interval");
    {
        char jobt = 'L';
        int n = 2;
        double vl = 1.25;
        double vu = 2.25;
        double d[2] = {2.0, 3.0};
        double e[2] = {0.5, 0.0};
        double pivmin = 1.0e-12;
        int eigcnt = 0;
        int lcnt = 0;
        int rcnt = 0;
        int info = -1;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &eigcnt, &lcnt, &rcnt, &info);

        ASSERT_EQ_INT(info, 0, "dlarrc LDL info");
        ASSERT_EQ_INT(lcnt, 0, "dlarrc LDL left count");
        ASSERT_EQ_INT(rcnt, 1, "dlarrc LDL right count");
        ASSERT_EQ_INT(eigcnt, 1, "dlarrc LDL interval count");
    }

    TEST_CASE("Quick return with n=0 leaves zero counts");
    {
        char jobt = 'T';
        int n = 0;
        double vl = 0.0;
        double vu = 1.0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double pivmin = 1.0e-12;
        int eigcnt = 7;
        int lcnt = 8;
        int rcnt = 9;
        int info = -1;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &eigcnt, &lcnt, &rcnt, &info);

        ASSERT_EQ_INT(info, 0, "dlarrc quick return info");
        ASSERT_EQ_INT(eigcnt, 0, "dlarrc quick return eigcnt");
        ASSERT_EQ_INT(lcnt, 0, "dlarrc quick return lcnt");
        ASSERT_EQ_INT(rcnt, 0, "dlarrc quick return rcnt");
    }
}

int main(void) {
    srand(42);
    test_dlarrc_basic();
    print_test_summary("dlarrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
