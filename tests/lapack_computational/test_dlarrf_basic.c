/* Test for dlarrf_ */
#include "../test_common.h"

extern void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap,
                    double *werr, double *spdiam, double *clgap, double *pivmin, double *sigma, double *dplus,
                    double *lplus, double *work, int *info);

static void test_dlarrf_basic(void) {
    TEST_SUITE("dlarrf_ basic");
    TEST_CASE("Rejects negative sizes");
    {
        int n = -1;
        int clstrt = 1;
        int clend = 1;
        int info = 0;
        double d[1] = {0.0};
        double l[1] = {0.0};
        double ld[1] = {0.0};
        double w[1] = {0.0};
        double wgap[1] = {0.0};
        double werr[1] = {0.0};
        double spdiam = 0.0;
        double clgap = 0.0;
        double pivmin = 0.0;
        double sigma = 0.0;
        double dplus[1] = {0.0};
        double lplus[1] = {0.0};
        double work[1] = {0.0};

        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work,
                &info);

        ASSERT_EQ_INT(-1, info, "dlarrf negative n info");
    }
    TEST_CASE("Copies and shifts the selected cluster");
    {
        int n = 3;
        int clstrt = 2;
        int clend = 3;
        int info = -1;
        double d[3] = {4.0, 7.0, 10.0};
        double l[3] = {1.0, 2.0, 3.0};
        double ld[3] = {0.5, 0.25, 0.125};
        double w[3] = {4.0, 6.5, 9.5};
        double wgap[3] = {0.0, 0.0, 0.0};
        double werr[3] = {0.0, 0.0, 0.0};
        double spdiam = 8.0;
        double clgap = 0.75;
        double pivmin = 0.0;
        double sigma = 0.0;
        double dplus[3] = {0.0, 0.0, 0.0};
        double lplus[3] = {0.0, 0.0, 0.0};
        double work[1] = {0.0};

        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work,
                &info);

        ASSERT_EQ_INT(0, info, "dlarrf shift info");
        ASSERT_EQ_DBL(6.5, sigma, 0.0, "dlarrf sigma uses cluster start eigenvalue");
        ASSERT_EQ_DBL(4.0, dplus[0], 0.0, "dlarrf keeps values before cluster");
        ASSERT_EQ_DBL(0.5, dplus[1], 0.0, "dlarrf shifts first cluster value");
        ASSERT_EQ_DBL(3.5, dplus[2], 0.0, "dlarrf shifts second cluster value");
        ASSERT_EQ_DBL(2.0, lplus[1], 0.0, "dlarrf copies l entries");
        ASSERT_EQ_DBL(0.125, pivmin, 0.0, "dlarrf pivmin from ld");
        ASSERT_EQ_DBL(0.75, wgap[1], 0.0, "dlarrf stores cluster gap");
    }
}

int main(void) {
    srand(42);
    test_dlarrf_basic();
    print_test_summary("dlarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
