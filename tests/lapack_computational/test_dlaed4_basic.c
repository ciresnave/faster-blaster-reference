/* Focused tests for dlaed4_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed4_(int *n, int *i, double *d, double *z, double *delta, double *rho, double *dlam, int *info);

static void test_dlaed4_basic(void) {
    TEST_SUITE("dlaed4_ basic");

    TEST_CASE("Rejects invalid I");
    {
        int n = 2;
        int i = 3;
        double d[2] = {1.0, 4.0};
        double z[2] = {1.0, 0.0};
        double delta[2] = {0.0, 0.0};
        double rho = 1.0;
        double dlam = 0.0;
        int info = 0;

        dlaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, -2, "dlaed4 invalid i");
    }

    TEST_CASE("Handles the N=1 shortcut");
    {
        int n = 1;
        int i = 1;
        double d[1] = {2.0};
        double z[1] = {3.0};
        double delta[1] = {0.0};
        double rho = 0.5;
        double dlam = 0.0;
        int info = 0;

        dlaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, 0, "dlaed4 n=1 info");
        ASSERT_EQ_DBL(dlam, 6.5, 1.0e-12, "dlaed4 n=1 eigenvalue");
        ASSERT_EQ_DBL(delta[0], 1.0, 1.0e-12, "dlaed4 n=1 delta");
    }

    TEST_CASE("Finds the second root of a 2x2 rank-one update");
    {
        const double root_half = 0.7071067811865475244;
        int n = 2;
        int i = 2;
        double d[2] = {1.0, 4.0};
        double z[2] = {root_half, root_half};
        double delta[2] = {0.0, 0.0};
        double rho = 2.0;
        double dlam = 0.0;
        int info = 0;

        dlaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, 0, "dlaed4 2x2 info");
        ASSERT_EQ_DBL(dlam, 0.5 * (7.0 + sqrt(13.0)), 1.0e-12, "dlaed4 second root");
        ASSERT_EQ_DBL(delta[0], 1.0 - dlam, 1.0e-12, "dlaed4 first delta component");
        ASSERT_EQ_DBL(delta[1], 4.0 - dlam, 1.0e-12, "dlaed4 second delta component");
    }
}

int main(void) {
    srand(42);
    test_dlaed4_basic();
    print_test_summary("dlaed4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
