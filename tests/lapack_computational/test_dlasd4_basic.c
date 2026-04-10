/* Focused tests for dlasd4_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasd4_(int *n, double *d, double *z, double *delta, double *rho, double *sigma, double *work, int *info);

static void test_dlasd4_basic(void) {
    TEST_SUITE("dlasd4_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        double d[1] = {5.0};
        double z[1] = {0.0};
        double delta[1] = {7.0};
        double rho = 1.0;
        double sigma = -1.0;
        double work[1] = {0.0};
        int info = 0;

        dlasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, -1, "dlasd4 invalid n");
    }

    TEST_CASE("Rejects negative RHO");
    {
        int n = 1;
        double d[1] = {5.0};
        double z[1] = {0.0};
        double delta[1] = {7.0};
        double rho = -1.0;
        double sigma = -1.0;
        double work[1] = {0.0};
        int info = 0;

        dlasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, -5, "dlasd4 invalid rho");
    }

    TEST_CASE("Quick-returns for zero-sized input");
    {
        int n = 0;
        double d[1] = {5.0};
        double z[1] = {0.0};
        double delta[1] = {7.0};
        double rho = 1.0;
        double sigma = -1.0;
        double work[1] = {0.0};
        int info = -1;

        dlasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasd4 zero-size info");
        ASSERT_EQ_DBL(sigma, 0.0, 0.0, "dlasd4 zero-size sigma");
        ASSERT_EQ_DBL(delta[0], 7.0, 0.0, "dlasd4 leaves delta untouched for zero size");
    }

    TEST_CASE("Uses the first diagonal value as the secular estimate");
    {
        int n = 3;
        double d[3] = {5.0, 7.5, 9.0};
        double z[3] = {1.0, 2.0, 3.0};
        double delta[3] = {0.0, 0.0, 0.0};
        double rho = 2.0;
        double sigma = -1.0;
        double work[3] = {0.0, 0.0, 0.0};
        int info = 0;

        dlasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasd4 active info");
        ASSERT_EQ_DBL(sigma, 5.0, 0.0, "dlasd4 sigma");
        ASSERT_EQ_DBL(delta[0], 0.0, 0.0, "dlasd4 delta0");
        ASSERT_EQ_DBL(delta[1], 2.5, 1.0e-12, "dlasd4 delta1");
        ASSERT_EQ_DBL(delta[2], 4.0, 1.0e-12, "dlasd4 delta2");
    }
}

int main(void) {
    srand(42);
    test_dlasd4_basic();
    print_test_summary("dlasd4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
