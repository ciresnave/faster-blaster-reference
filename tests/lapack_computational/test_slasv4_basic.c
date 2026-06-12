/* Test for slasv4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv4_(float *d1, float *d2, float *d3, float *d4, float *rtol1, float *rtol2, float *sigma, float *theta, float *cs, float *sn, int *info);

static void test_slasv4_basic(void) {
    TEST_SUITE("slasv4_ basic");

    TEST_CASE("missing required pointer reports an argument error");
    {
        float d2 = 2.0F;
        float d3 = 3.0F;
        float d4 = 4.0F;
        float rtol1 = -1.0F;
        float rtol2 = -1.0F;
        float sigma = -1.0F;
        float theta = -1.0F;
        float cs = -1.0F;
        float sn = -1.0F;
        int info = 0;

        slasv4_(NULL, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(-1, info, "slasv4_ null required pointer info");
    }

    TEST_CASE("zero d1 and d3 returns absolute d2 with identity rotation");
    {
        float d1 = 0.0F;
        float d2 = -4.0F;
        float d3 = 0.0F;
        float d4 = 7.0F;
        float rtol1 = -1.0F;
        float rtol2 = -1.0F;
        float sigma = -1.0F;
        float theta = -1.0F;
        float cs = -1.0F;
        float sn = -1.0F;
        int info = -1;

        slasv4_(&d1, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(0, info, "slasv4_ zero d1/d3 info");
        ASSERT_EQ_FLT(sigma, 4.0F, 0.0F, "slasv4_ zero d1/d3 sigma");
        ASSERT_EQ_FLT(cs, 1.0F, 0.0F, "slasv4_ zero d1/d3 cs");
        ASSERT_EQ_FLT(sn, 0.0F, 0.0F, "slasv4_ zero d1/d3 sn");
        ASSERT_EQ_FLT(theta, 0.0F, 0.0F, "slasv4_ zero d1/d3 theta");
    }

    TEST_CASE("zero d2 and d3 returns absolute d1 with identity rotation");
    {
        float d1 = -3.0F;
        float d2 = 0.0F;
        float d3 = 0.0F;
        float d4 = 7.0F;
        float rtol1 = -1.0F;
        float rtol2 = -1.0F;
        float sigma = -1.0F;
        float theta = -1.0F;
        float cs = -1.0F;
        float sn = -1.0F;
        int info = -1;

        slasv4_(&d1, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(0, info, "slasv4_ zero d2/d3 info");
        ASSERT_EQ_FLT(sigma, 3.0F, 0.0F, "slasv4_ zero d2/d3 sigma");
        ASSERT_EQ_FLT(cs, 1.0F, 0.0F, "slasv4_ zero d2/d3 cs");
        ASSERT_EQ_FLT(sn, 0.0F, 0.0F, "slasv4_ zero d2/d3 sn");
        ASSERT_EQ_FLT(theta, 0.0F, 0.0F, "slasv4_ zero d2/d3 theta");
    }

    TEST_CASE("general case computes sigma theta and tolerances from the 2x2 system");
    {
        float d1 = 3.0F;
        float d2 = 0.0F;
        float d3 = 4.0F;
        float d4 = 7.0F;
        float rtol1 = -1.0F;
        float rtol2 = -1.0F;
        float sigma = -1.0F;
        float theta = -1.0F;
        float cs = -1.0F;
        float sn = -1.0F;
        int info = -1;

        slasv4_(&d1, &d2, &d3, &d4, &rtol1, &rtol2, &sigma, &theta, &cs, &sn, &info);

        ASSERT_EQ_INT(0, info, "slasv4_ general case info");
        ASSERT_EQ_FLT(sigma, 5.0F, 1.0E-6F, "slasv4_ general case sigma");
        ASSERT_EQ_FLT(theta, 0.92729521F, 1.0E-6F, "slasv4_ general case theta");
        ASSERT_EQ_FLT(cs, 1.0F, 0.0F, "slasv4_ general case cs");
        ASSERT_EQ_FLT(sn, 0.0F, 0.0F, "slasv4_ general case sn");
        ASSERT_EQ_FLT(rtol1, 5.0F * FLT_EPSILON, 1.0E-6F * FLT_EPSILON, "slasv4_ general case rtol1");
        ASSERT_EQ_FLT(rtol2, 0.0F, 0.0F, "slasv4_ general case rtol2");
    }
}

int main(void) {
    srand(42);
    test_slasv4_basic();
    print_test_summary("slasv4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
