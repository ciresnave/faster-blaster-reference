/* Focused tests for dlaed6_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaed6_(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit, double *tau, int *info);

static void test_dlaed6_basic(void) {
    TEST_SUITE("dlaed6_ basic");

    TEST_CASE("Rejects invalid KNITER");
    {
        int kniter = -1;
        int orgati = 0;
        double rho = 1.0;
        double d[3] = {-1.0, 1.0, 3.0};
        double z[3] = {1.0, 0.0, 0.0};
        double finit = 0.0;
        double tau = 0.0;
        int info = 0;

        dlaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, -1, "dlaed6 invalid kniter");
    }

    TEST_CASE("Rejects negative RHO");
    {
        int kniter = 2;
        int orgati = 0;
        double rho = -1.0;
        double d[3] = {-1.0, 1.0, 3.0};
        double z[3] = {1.0, 0.0, 0.0};
        double finit = 0.0;
        double tau = 0.0;
        int info = 0;

        dlaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, -3, "dlaed6 negative rho");
    }

    TEST_CASE("Finds the root between d1 and d2 when ORGATI is false");
    {
        int kniter = 2;
        int orgati = 0;
        double rho = 1.0;
        double d[3] = {-1.0, 1.0, 3.0};
        double z[3] = {1.0, 0.0, 0.0};
        double finit = 0.5;
        double tau = 0.0;
        int info = 0;

        dlaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, 0, "dlaed6 lower interval info");
        ASSERT_EQ_DBL(tau, 0.0, 1.0e-10, "dlaed6 lower interval root");
    }

    TEST_CASE("Finds the root between d2 and d3 when ORGATI is true");
    {
        int kniter = 2;
        int orgati = 1;
        double rho = 1.0;
        double d[3] = {-1.0, 1.0, 3.0};
        double z[3] = {0.0, 1.0, 0.0};
        double finit = -0.5;
        double tau = 0.0;
        int info = 0;

        dlaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, 0, "dlaed6 upper interval info");
        ASSERT_EQ_DBL(tau, 2.0, 1.0e-10, "dlaed6 upper interval root");
    }
}

int main(void) {
    srand(42);
    test_dlaed6_basic();
    print_test_summary("dlaed6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
