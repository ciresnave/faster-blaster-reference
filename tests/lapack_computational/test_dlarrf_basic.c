/* Test for dlarrf_ */
#include "../test_common.h"

extern void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap,
                    double *werr, double *spdiam, double *clgapl, double *clgapr, double *pivmin, double *sigma,
                    double *dplus, double *lplus, double *work, int *info);

static void dlarrf_fill_case(double *d, double *l, double *ld) {
    d[0] = 4.0;
    d[1] = 7.0;
    d[2] = 10.0;
    l[0] = 0.25;
    l[1] = 0.5;
    l[2] = 0.0;
    ld[0] = 1.0;
    ld[1] = 3.5;
    ld[2] = 0.0;
}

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
        double clgapl = 0.0;
        double clgapr = 0.0;
        double pivmin = 0.0;
        double sigma = 0.0;
        double dplus[1] = {0.0};
        double lplus[1] = {0.0};
        double work[1] = {0.0};

        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgapl, &clgapr, &pivmin, &sigma, dplus, lplus,
                work, &info);

        ASSERT_EQ_INT(-1, info, "dlarrf negative n info");
    }
    TEST_CASE("Chooses the left shift when the left gap is larger");
    {
        int n = 3;
        int clstrt = 2;
        int clend = 3;
        int info = -1;
        double d[3];
        double l[3];
        double ld[3];
        double w[3] = {1.0, 4.0, 4.3};
        double wgap[3] = {3.0, 0.3, 0.0};
        double werr[3] = {0.1, 0.05, 0.05};
        double spdiam = 9.0;
        double clgapl = 2.0;
        double clgapr = 0.25;
        double pivmin = 0.1;
        double sigma = 0.0;
        double dplus[3] = {0.0, 0.0, 0.0};
        double lplus[3] = {0.0, 0.0, 0.0};
        double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        dlarrf_fill_case(d, l, ld);
        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgapl, &clgapr, &pivmin, &sigma, dplus, lplus,
                work, &info);

        ASSERT_EQ_INT(0, info, "dlarrf left shift info");
        ASSERT_EQ_DBL(3.45, sigma, 1.0e-12, "dlarrf left sigma");
        ASSERT_EQ_DBL(0.55, dplus[0], 1.0e-12, "dlarrf left first pivot");
        ASSERT_EQ_DBL(1.7318181818181817, dplus[1], 1.0e-12, "dlarrf left second pivot");
        ASSERT_EQ_DBL(-0.5235602094240838, dplus[2], 1.0e-4, "dlarrf left third pivot");
        ASSERT_EQ_DBL(1.8181818181818181, lplus[0], 1.0e-12, "dlarrf left first multiplier");
        ASSERT_EQ_DBL(2.021002021002021, lplus[1], 1.0e-5, "dlarrf left second multiplier");
        ASSERT_EQ_DBL(2.0, wgap[1], 0.0, "dlarrf preserves left cluster gap");
        ASSERT_EQ_DBL(0.1, pivmin, 0.0, "dlarrf does not overwrite pivmin");
        ASSERT_EQ_DBL(3.45, work[0], 1.0e-12, "dlarrf work stores sigma");
    }
    TEST_CASE("Chooses the right shift when the right gap is larger");
    {
        int n = 3;
        int clstrt = 1;
        int clend = 2;
        int info = -1;
        double d[3];
        double l[3];
        double ld[3];
        double w[3] = {2.0, 2.2, 6.0};
        double wgap[3] = {0.2, 3.0, 0.0};
        double werr[3] = {0.1, 0.1, 0.05};
        double spdiam = 8.0;
        double clgapl = 0.0;
        double clgapr = 2.0;
        double pivmin = 0.05;
        double sigma = 0.0;
        double dplus[3] = {0.0, 0.0, 0.0};
        double lplus[3] = {0.0, 0.0, 0.0};
        double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        dlarrf_fill_case(d, l, ld);
        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgapl, &clgapr, &pivmin, &sigma, dplus, lplus,
                work, &info);

        ASSERT_EQ_INT(0, info, "dlarrf right shift info");
        ASSERT_EQ_DBL(2.8, sigma, 1.0e-12, "dlarrf right sigma");
        ASSERT_EQ_DBL(1.2, dplus[0], 1.0e-12, "dlarrf right first pivot");
        ASSERT_EQ_DBL(3.3666666666666667, dplus[1], 1.0e-12, "dlarrf right second pivot");
        ASSERT_EQ_DBL(3.5613861386138614, dplus[2], 1.0e-12, "dlarrf right third pivot");
        ASSERT_EQ_DBL(0.8333333333333334, lplus[0], 1.0e-12, "dlarrf right first multiplier");
        ASSERT_EQ_DBL(1.0396039603960396, lplus[1], 1.0e-12, "dlarrf right second multiplier");
        ASSERT_EQ_DBL(2.0, wgap[1], 0.0, "dlarrf preserves right cluster gap");
        ASSERT_EQ_DBL(0.05, pivmin, 0.0, "dlarrf right pivmin unchanged");
        ASSERT_EQ_DBL(2.8, work[0], 1.0e-12, "dlarrf right work stores sigma");
    }
}

int main(void) {
    srand(42);
    test_dlarrf_basic();
    print_test_summary("dlarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
