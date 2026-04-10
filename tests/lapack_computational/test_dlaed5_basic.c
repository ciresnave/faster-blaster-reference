/* Focused tests for dlaed5_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed5_(int *i, double *d, double *z, double *delta, double *rho, double *dlam);

static void test_dlaed5_basic(void) {
    TEST_SUITE("dlaed5_ basic");

    TEST_CASE("Rejects an out-of-range eigenvalue index safely");
    {
        int i = 0;
        double d[2] = {1.0, 4.0};
        double z[2] = {0.0, 1.0};
        double delta[2] = {9.0, 9.0};
        double rho = 2.0;
        double dlam = 7.0;

        dlaed5_(&i, d, z, delta, &rho, &dlam);

        ASSERT_EQ_DBL(dlam, 0.0, 1.0e-12, "dlaed5 invalid index root");
        ASSERT_EQ_DBL(delta[0], 0.0, 1.0e-12, "dlaed5 invalid index first delta");
        ASSERT_EQ_DBL(delta[1], 0.0, 1.0e-12, "dlaed5 invalid index second delta");
    }

    TEST_CASE("Computes both 2x2 secular roots and normalized delta vectors");
    {
        const double root_half = 0.7071067811865475244;
        int i1 = 1;
        int i2 = 2;
        double d[2] = {1.0, 4.0};
        double z[2] = {root_half, root_half};
        double delta1[2] = {0.0, 0.0};
        double delta2[2] = {0.0, 0.0};
        double rho = 2.0;
        double dlam1 = 0.0;
        double dlam2 = 0.0;
        double dot = 0.0;
        double norm1 = 0.0;
        double norm2 = 0.0;

        dlaed5_(&i1, d, z, delta1, &rho, &dlam1);
        dlaed5_(&i2, d, z, delta2, &rho, &dlam2);

        norm1 = sqrt((delta1[0] * delta1[0]) + (delta1[1] * delta1[1]));
        norm2 = sqrt((delta2[0] * delta2[0]) + (delta2[1] * delta2[1]));
        dot = (delta1[0] * delta2[0]) + (delta1[1] * delta2[1]);

        ASSERT_EQ_DBL(dlam1, 0.5 * (7.0 - sqrt(13.0)), 1.0e-12, "dlaed5 first root");
        ASSERT_EQ_DBL(dlam2, 0.5 * (7.0 + sqrt(13.0)), 1.0e-12, "dlaed5 second root");
        ASSERT_EQ_DBL(norm1, 1.0, 1.0e-12, "dlaed5 first delta norm");
        ASSERT_EQ_DBL(norm2, 1.0, 1.0e-12, "dlaed5 second delta norm");
        ASSERT_EQ_DBL(dot, 0.0, 1.0e-12, "dlaed5 delta vectors orthogonal");
    }
}

int main(void) {
    srand(42);
    test_dlaed5_basic();
    print_test_summary("dlaed5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
