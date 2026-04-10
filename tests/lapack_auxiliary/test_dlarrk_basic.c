/* Test for dlarrk_ */
#include "../test_common.h"

extern void dlarrk_(int *n, int *kl, int *ku, double *gl, double *gu, double *d, double *e2, double *pivmin, double *reltol, double *w, double *werr, int *info);

static void test_dlarrk_basic(void) {
    TEST_SUITE("dlarrk_ basic");
    TEST_CASE("Quick returns for empty input");
    {
    int n = 0;
    int kl = 0;
    int ku = 0;
    double gl[1] = {0.0};
    double gu[1] = {0.0};
    double d[1] = {0.0};
    double e2[1] = {0.0};
    double pivmin[1] = {0.0};
    double reltol[1] = {0.0};
    double w[1] = {0.0};
    double werr[1] = {0.0};
    int info = 0;
        dlarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, w, werr, &info);
    ASSERT_TRUE(info == 0, "dlarrk_ smoke test (n=0)");
    ASSERT_EQ_DBL(0.0, w[0], 0.0, "dlarrk empty w");
    ASSERT_EQ_DBL(0.0, werr[0], 0.0, "dlarrk empty werr");
    }
    TEST_CASE("Approximates kth eigenvalue by bisection");
    {
        int n = 4;
        int kl = 2;
        int ku = 2;
        double gl[1] = {0.0};
        double gu[1] = {8.0};
        double d[4] = {1.0, 2.0, 4.0, 7.0};
        double e2[4] = {0.0, 0.0, 0.0, 0.0};
        double pivmin[1] = {1.0e-12};
        double reltol[1] = {1.0e-12};
        double w[1] = {0.0};
        double werr[1] = {0.0};
        int info = -1;

        dlarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, w, werr, &info);

        ASSERT_EQ_INT(0, info, "dlarrk bisection info");
        ASSERT_EQ_DBL(2.0, w[0], 5.0e-6, "dlarrk second eigenvalue estimate");
        ASSERT_TRUE(werr[0] > 0.0, "dlarrk positive error bound");
    }
}

int main(void) {
    srand(42);
    test_dlarrk_basic();
    print_test_summary("dlarrk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
