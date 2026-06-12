/* Test for dlasv4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasv4_(double *d1, double *d2, double *d3, double *d4, double *rtol1, double *rtol2, double *sigma, double *theta, double *cs, double *sn, int *info);

static void test_dlasv4_basic(void) {
    TEST_SUITE("dlasv4_ basic");

    TEST_CASE("missing required pointer reports an argument error");
    {
        double d2 = 2.0;
        double d3 = 3.0;
        double d4 = 4.0;
        double rtol1 = -1.0;
        double rtol2 = -1.0;
        double sigma = -1.0;
        double theta = -1.0;
        double cs = -1.0;
        double sn = -1.0;
        int info = 0;

        dlasv4_(NULL, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(-1, info, "dlasv4_ null required pointer info");
    }

    TEST_CASE("zero d1 and d3 returns absolute d2 with identity rotation");
    {
        double d1 = 0.0;
        double d2 = -4.0;
        double d3 = 0.0;
        double d4 = 7.0;
        double rtol1 = -1.0;
        double rtol2 = -1.0;
        double sigma = -1.0;
        double theta = -1.0;
        double cs = -1.0;
        double sn = -1.0;
        int info = -1;

        dlasv4_(&d1, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(0, info, "dlasv4_ zero d1/d3 info");
        ASSERT_EQ_DBL(sigma, 4.0, 0.0, "dlasv4_ zero d1/d3 sigma");
        ASSERT_EQ_DBL(cs, 1.0, 0.0, "dlasv4_ zero d1/d3 cs");
        ASSERT_EQ_DBL(sn, 0.0, 0.0, "dlasv4_ zero d1/d3 sn");
        ASSERT_EQ_DBL(theta, 0.0, 0.0, "dlasv4_ zero d1/d3 theta");
    }

    TEST_CASE("zero d2 and d3 returns absolute d1 with identity rotation");
    {
        double d1 = -3.0;
        double d2 = 0.0;
        double d3 = 0.0;
        double d4 = 7.0;
        double rtol1 = -1.0;
        double rtol2 = -1.0;
        double sigma = -1.0;
        double theta = -1.0;
        double cs = -1.0;
        double sn = -1.0;
        int info = -1;

        dlasv4_(&d1, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(0, info, "dlasv4_ zero d2/d3 info");
        ASSERT_EQ_DBL(sigma, 3.0, 0.0, "dlasv4_ zero d2/d3 sigma");
        ASSERT_EQ_DBL(cs, 1.0, 0.0, "dlasv4_ zero d2/d3 cs");
        ASSERT_EQ_DBL(sn, 0.0, 0.0, "dlasv4_ zero d2/d3 sn");
        ASSERT_EQ_DBL(theta, 0.0, 0.0, "dlasv4_ zero d2/d3 theta");
    }

    TEST_CASE("general case computes sigma theta and tolerances from the 2x2 system");
    {
        double d1 = 3.0;
        double d2 = 0.0;
        double d3 = 4.0;
        double d4 = 7.0;
        double rtol1 = -1.0;
        double rtol2 = -1.0;
        double sigma = -1.0;
        double theta = -1.0;
        double cs = -1.0;
        double sn = -1.0;
        int info = -1;

        dlasv4_(&d1, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(0, info, "dlasv4_ general case info");
        ASSERT_EQ_DBL(sigma, 5.0, 1.0E-12, "dlasv4_ general case sigma");
        ASSERT_EQ_DBL(theta, 0.9272952180016122, 1.0E-12, "dlasv4_ general case theta");
        ASSERT_EQ_DBL(cs, 1.0, 0.0, "dlasv4_ general case cs");
        ASSERT_EQ_DBL(sn, 0.0, 0.0, "dlasv4_ general case sn");
        ASSERT_EQ_DBL(rtol1, 5.0 * DBL_EPSILON, DBL_EPSILON * 1.0E-12, "dlasv4_ general case rtol1");
        ASSERT_EQ_DBL(rtol2, 0.0, 0.0, "dlasv4_ general case rtol2");
    }
}

int main(void) {
    srand(42);
    test_dlasv4_basic();
    print_test_summary("dlasv4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
