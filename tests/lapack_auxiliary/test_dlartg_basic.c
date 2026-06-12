#include "../test_common.h"

extern void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r);

static void test_dlartg_basic(void) {
    TEST_SUITE("dlartg_ basic");
    TEST_CASE("3-4-5 real Givens rotation");
    {
        double f = 3.0;
        double g = 4.0;
        double cs = 0.0;
        double sn = 0.0;
        double r = 0.0;

        dlartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_DBL(cs, 0.6, 1.0E-12, "dlartg cosine");
        ASSERT_EQ_DBL(sn, 0.8, 1.0E-12, "dlartg sine");
        ASSERT_EQ_DBL(r, 5.0, 1.0E-12, "dlartg radius");
        ASSERT_EQ_DBL((cs * cs) + (sn * sn), 1.0, 1.0E-12, "dlartg unit rotation");
        ASSERT_EQ_DBL((-sn * f) + (cs * g), 0.0, 1.0E-12, "dlartg annihilates second component");
    }

    TEST_CASE("Handles zero f with negative g using LAPACK sign convention");
    {
        double f = 0.0;
        double g = -2.0;
        double cs = -1.0;
        double sn = 0.0;
        double r = 0.0;

        dlartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_DBL(cs, 0.0, 1.0E-12, "dlartg zero-f cosine");
        ASSERT_EQ_DBL(sn, -1.0, 1.0E-12, "dlartg zero-f sine sign");
        ASSERT_EQ_DBL(r, 2.0, 1.0E-12, "dlartg zero-f radius magnitude");
    }

    TEST_CASE("Scales large inputs without losing sign or orthogonality");
    {
        double f = -3.0e200;
        double g = 4.0e200;
        double cs = 0.0;
        double sn = 0.0;
        double r = 0.0;

        dlartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_DBL(cs, 0.6, 1.0E-12, "dlartg scaled cosine");
        ASSERT_EQ_DBL(sn, -0.8, 1.0E-12, "dlartg scaled sine");
        ASSERT_EQ_DBL(r, -5.0e200, 1.0e188, "dlartg scaled radius");
        ASSERT_EQ_DBL((cs * cs) + (sn * sn), 1.0, 1.0E-12, "dlartg scaled unit rotation");
        ASSERT_EQ_DBL((-sn * f) + (cs * g), 0.0, 1.0e188, "dlartg scaled annihilation");
    }
}

int main(void) {
    srand(42);
    test_dlartg_basic();
    print_test_summary("dlartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
