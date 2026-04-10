/* Test for dlarrb_ */
#include "../test_common.h"

extern void dlarrb_(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2, int *offset,
                    double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin, double *spdiam,
                    int *twist, int *info);

static void test_dlarrb_basic(void) {
    TEST_SUITE("dlarrb_ basic");
    TEST_CASE("Quick return for empty matrix");
    {
        int n = 0;
        double d[1] = {0.0};
        double lld[1] = {0.0};
        int ifirst = 0;
        int ilast = 0;
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        int offset = 0;
        double w[1] = {0.0};
        double wgap[1] = {0.0};
        double werr[1] = {0.0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        double pivmin = 0.0;
        double spdiam = 0.0;
        int twist = 0;
        int info = -1;

        dlarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(0, info, "dlarrb quick return info");
    }
    TEST_CASE("Refines single eigenvalue interval");
    {
        int n = 1;
        double d[1] = {2.0};
        double lld[1] = {0.0};
        int ifirst = 1;
        int ilast = 1;
        double rtol1 = 0.05;
        double rtol2 = 0.05;
        int offset = 0;
        double w[1] = {2.0};
        double wgap[1] = {1.0};
        double werr[1] = {0.5};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        double pivmin = 1.0e-12;
        double spdiam = 1.0;
        int twist = 99;
        int info = -1;

        dlarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(0, info, "dlarrb refine info");
        ASSERT_TRUE(w[0] > 1.9 && w[0] < 2.1, "dlarrb refined eigenvalue near diagonal");
        ASSERT_TRUE(werr[0] < 0.5, "dlarrb reduced eigenvalue error");
    }
}

int main(void) {
    srand(42);
    test_dlarrb_basic();
    print_test_summary("dlarrb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
