/* Focused tests for slasdx_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasdx_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *z, float *deltak, float *delta,
                    float *rho, int *nk, float *z2, float *work, int *info);

static void test_slasdx_basic(void) {
    TEST_SUITE("slasdx_ basic");

    TEST_CASE("Rejects negative NL");
    {
        int icompq = 0;
        int nl = -1;
        int nr = 0;
        int sqre = 0;
        float d[2] = {1.0F, 2.0F};
        float z[2] = {0.0F, 0.0F};
        float deltak[2] = {0.0F, 0.0F};
        float delta[2] = {0.0F, 0.0F};
        float rho = 3.0F;
        int nk = 0;
        float z2[2] = {0.0F, 0.0F};
        float work[4] = {0.0F};
        int info = 0;

        slasdx_(&icompq, &nl, &nr, &sqre, d, z, deltak, delta, &rho, &nk, z2, work, &info);

        ASSERT_EQ_INT(info, -2, "slasdx invalid nl");
    }

    TEST_CASE("Stores RHO in the merged singular value slot");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        float d[3] = {-1.0F, -1.0F, -1.0F};
        float z[3] = {0.0F, 0.0F, 0.0F};
        float deltak[3] = {0.0F, 0.0F, 0.0F};
        float delta[3] = {0.0F, 0.0F, 0.0F};
        float rho = 4.5F;
        int nk = 0;
        float z2[3] = {0.0F, 0.0F, 0.0F};
        float work[6] = {0.0F};
        int info = -1;

        slasdx_(&icompq, &nl, &nr, &sqre, d, z, deltak, delta, &rho, &nk, z2, work, &info);

        ASSERT_EQ_INT(info, 0, "slasdx active info");
        ASSERT_EQ_FLT(d[0], 0.0F, 0.0F, "slasdx left value");
        ASSERT_EQ_FLT(d[1], 0.0F, 0.0F, "slasdx right value");
        ASSERT_EQ_FLT(d[2], 4.5F, 0.0F, "slasdx rho value");
    }
}

int main(void) {
    srand(42);
    test_slasdx_basic();
    print_test_summary("slasdx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
