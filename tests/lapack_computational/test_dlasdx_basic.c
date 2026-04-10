/* Focused tests for dlasdx_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasdx_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *z, double *deltak, double *delta,
                    double *rho, int *nk, double *z2, double *work, int *info);

static void test_dlasdx_basic(void) {
    TEST_SUITE("dlasdx_ basic");

    TEST_CASE("Rejects invalid SQRE");
    {
        int icompq = 0;
        int nl = 0;
        int nr = 0;
        int sqre = 2;
        double d[1] = {1.0};
        double z[1] = {0.0};
        double deltak[1] = {0.0};
        double delta[1] = {0.0};
        double rho = 3.0;
        int nk = 0;
        double z2[1] = {0.0};
        double work[2] = {0.0};
        int info = 0;

        dlasdx_(&icompq, &nl, &nr, &sqre, d, z, deltak, delta, &rho, &nk, z2, work, &info);

        ASSERT_EQ_INT(info, -4, "dlasdx invalid sqre");
    }

    TEST_CASE("Stores RHO in the merged singular value slot");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 1;
        double d[3] = {-1.0, -1.0, -1.0};
        double z[3] = {0.0, 0.0, 0.0};
        double deltak[3] = {0.0, 0.0, 0.0};
        double delta[3] = {0.0, 0.0, 0.0};
        double rho = 6.25;
        int nk = 0;
        double z2[3] = {0.0, 0.0, 0.0};
        double work[6] = {0.0};
        int info = -1;

        dlasdx_(&icompq, &nl, &nr, &sqre, d, z, deltak, delta, &rho, &nk, z2, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasdx active info");
        ASSERT_EQ_DBL(d[0], 0.0, 0.0, "dlasdx left value");
        ASSERT_EQ_DBL(d[1], 0.0, 0.0, "dlasdx right value");
        ASSERT_EQ_DBL(d[2], 6.25, 0.0, "dlasdx rho value");
    }
}

int main(void) {
    srand(42);
    test_dlasdx_basic();
    print_test_summary("dlasdx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
