/* Focused tests for slaed6_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau, int *info);

static void test_slaed6_basic(void) {
    TEST_SUITE("slaed6_ basic");

    TEST_CASE("Rejects invalid KNITER");
    {
        int kniter = -1;
        int orgati = 0;
        float rho = 1.0F;
        float d[3] = {-1.0F, 1.0F, 3.0F};
        float z[3] = {1.0F, 0.0F, 0.0F};
        float finit = 0.0F;
        float tau = 0.0F;
        int info = 0;

        slaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, -1, "slaed6 invalid kniter");
    }

    TEST_CASE("Rejects negative RHO");
    {
        int kniter = 2;
        int orgati = 0;
        float rho = -1.0F;
        float d[3] = {-1.0F, 1.0F, 3.0F};
        float z[3] = {1.0F, 0.0F, 0.0F};
        float finit = 0.0F;
        float tau = 0.0F;
        int info = 0;

        slaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, -3, "slaed6 negative rho");
    }

    TEST_CASE("Finds the root between d1 and d2 when ORGATI is false");
    {
        int kniter = 2;
        int orgati = 0;
        float rho = 1.0F;
        float d[3] = {-1.0F, 1.0F, 3.0F};
        float z[3] = {1.0F, 0.0F, 0.0F};
        float finit = 0.5F;
        float tau = 0.0F;
        int info = 0;

        slaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, 0, "slaed6 lower interval info");
        ASSERT_EQ_FLT(tau, 0.0F, 1.0e-4F, "slaed6 lower interval root");
    }

    TEST_CASE("Finds the root between d2 and d3 when ORGATI is true");
    {
        int kniter = 2;
        int orgati = 1;
        float rho = 1.0F;
        float d[3] = {-1.0F, 1.0F, 3.0F};
        float z[3] = {0.0F, 1.0F, 0.0F};
        float finit = -0.5F;
        float tau = 0.0F;
        int info = 0;

        slaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_INT(info, 0, "slaed6 upper interval info");
        ASSERT_EQ_FLT(tau, 2.0F, 1.0e-4F, "slaed6 upper interval root");
    }
}

int main(void) {
    srand(42);
    test_slaed6_basic();
    print_test_summary("slaed6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
