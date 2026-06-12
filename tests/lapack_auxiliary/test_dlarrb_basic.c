/* Test for dlarrb_ */
#include "../test_common.h"

extern void dlarrb_(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2, int *offset,
                    double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin, double *spdiam,
                    int *twist, int *info);

static double dlarrb_small_eigenvalue(void) {
    return 0.5 * (3.0 - sqrt(5.0));
}

static double dlarrb_large_eigenvalue(void) {
    return 0.5 * (3.0 + sqrt(5.0));
}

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

        ASSERT_EQ_INT(info, 0, "dlarrb quick return info");
    }

    TEST_CASE("Refines both eigenvalues of a coupled 2x2 factorization");
    {
        int n = 2;
        double d[2] = {1.0, 1.0};
        double lld[1] = {1.0};
        int ifirst = 1;
        int ilast = 2;
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        int offset = 0;
        double w[2] = {0.45, 2.55};
        double wgap[2] = {2.0, 2.0};
        double werr[2] = {0.35, 0.35};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        double pivmin = 1.0e-12;
        double spdiam = 3.0;
        int twist = 1;
        int info = -1;
        double lambda_small = dlarrb_small_eigenvalue();
        double lambda_large = dlarrb_large_eigenvalue();

        dlarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(info, 0, "dlarrb coupled refine info");
        ASSERT_EQ_DBL(w[0], lambda_small, 1.0e-12, "dlarrb smallest eigenvalue");
        ASSERT_EQ_DBL(w[1], lambda_large, 1.0e-12, "dlarrb largest eigenvalue");
        ASSERT_TRUE(werr[0] < 0.35, "dlarrb reduced smallest eigenvalue error");
        ASSERT_TRUE(werr[1] < 0.35, "dlarrb reduced largest eigenvalue error");
        ASSERT_TRUE(wgap[0] > 1.0, "dlarrb updated eigenvalue gap");
        ASSERT_EQ_INT(twist, 1, "dlarrb preserves twist input");
    }

    TEST_CASE("Refines subset interval with nonzero offset");
    {
        int n = 2;
        double d[2] = {1.0, 1.0};
        double lld[1] = {1.0};
        int ifirst = 2;
        int ilast = 2;
        double rtol1 = 1.0e-12;
        double rtol2 = 1.0e-12;
        int offset = 1;
        double w[1] = {2.55};
        double wgap[1] = {2.0};
        double werr[1] = {0.40};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        double pivmin = 1.0e-12;
        double spdiam = 3.0;
        int twist = 2;
        int info = -1;
        double lambda_large = dlarrb_large_eigenvalue();

        dlarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(info, 0, "dlarrb offset refine info");
        ASSERT_EQ_DBL(w[0], lambda_large, 1.0e-12, "dlarrb offset eigenvalue");
        ASSERT_TRUE(werr[0] < 0.40, "dlarrb offset reduced eigenvalue error");
        ASSERT_EQ_INT(twist, 2, "dlarrb preserves offset twist input");
    }
}

int main(void) {
    srand(42);
    test_dlarrb_basic();
    print_test_summary("dlarrb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
