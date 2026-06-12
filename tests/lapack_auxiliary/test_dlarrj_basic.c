/* Test for dlarrj_ */
#include "../test_common.h"

extern void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset, double *w,
                    double *werr, double *work, int *iwork, double *pivmin, double *spdiam, int *info);

static double dlarrj_eigen_lo(void) {
    return 1.6972243622680054;
}

static double dlarrj_eigen_hi(void) {
    return 5.302775637731995;
}

static void test_dlarrj_basic(void) {
    TEST_SUITE("dlarrj_ basic");
    TEST_CASE("Quick returns on empty matrix");
    {
        int n = 0;
        double d[1] = {0.0};
        double e2[1] = {0.0};
        int ifirst = 1;
        int ilast = 0;
        double rtol = 1.0e-12;
        int offset = 0;
        double w[1] = {3.0};
        double werr[1] = {1.0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        double pivmin = 1.0e-12;
        double spdiam = 1.0;
        int info = -1;

        dlarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &pivmin, &spdiam, &info);

        ASSERT_EQ_INT(0, info, "dlarrj empty info");
        ASSERT_EQ_DBL(3.0, w[0], 0.0, "dlarrj empty leaves eigenvalue estimate");
        ASSERT_EQ_DBL(1.0, werr[0], 0.0, "dlarrj empty leaves error estimate");
    }
    TEST_CASE("Refines coupled 2x2 eigenvalue intervals");
    {
        int n = 2;
        double d[2] = {2.0, 5.0};
        double e2[2] = {1.0, 0.0};
        int ifirst = 1;
        int ilast = 2;
        double rtol = 1.0e-12;
        int offset = 0;
        double w[2] = {1.9, 5.1};
        double werr[2] = {0.5, 0.5};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        double pivmin = 1.0e-12;
        double spdiam = 5.0;
        int info = -1;

        dlarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &pivmin, &spdiam, &info);

        ASSERT_EQ_INT(0, info, "dlarrj refinement info");
        ASSERT_EQ_DBL(dlarrj_eigen_lo(), w[0], 1.0e-12, "dlarrj refined lower eigenvalue");
        ASSERT_EQ_DBL(dlarrj_eigen_hi(), w[1], 1.0e-12, "dlarrj refined upper eigenvalue");
        ASSERT_TRUE(werr[0] < 0.5, "dlarrj shrank lower error bound");
        ASSERT_TRUE(werr[1] < 0.5, "dlarrj shrank upper error bound");
    }
    TEST_CASE("Honors offset when refining a subset");
    {
        int n = 4;
        double d[4] = {1.0, 2.0, 4.0, 7.0};
        double e2[4] = {0.0, 0.0, 0.0, 0.0};
        int ifirst = 2;
        int ilast = 3;
        double rtol = 1.0e-12;
        int offset = 1;
        double w[3] = {2.3, 4.4, 99.0};
        double werr[3] = {0.5, 0.6, 1.0};
        double work[8] = {0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        double pivmin = 1.0e-12;
        double spdiam = 6.0;
        int info = -1;

        dlarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &pivmin, &spdiam, &info);

        ASSERT_EQ_INT(0, info, "dlarrj subset info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0e-12, "dlarrj subset first value");
        ASSERT_EQ_DBL(4.0, w[1], 1.0e-12, "dlarrj subset second value");
        ASSERT_EQ_DBL(99.0, w[2], 0.0, "dlarrj leaves values outside subset alone");
    }
}

int main(void) {
    srand(42);
    test_dlarrj_basic();
    print_test_summary("dlarrj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
