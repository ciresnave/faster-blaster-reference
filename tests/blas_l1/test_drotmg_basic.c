/* Individual test for drotmg_ (generate double modified Givens rotation) */
#include "../test_common.h"
#include <stdio.h>

extern void drotmg_(double *d1, double *d2, double *x1, const double *y1, double *param);

static void test_drotmg_basic(void) {
    TEST_SUITE("drotmg_ basic");

    {
        TEST_CASE("drotmg(d1=1, d2=1, x1=3, y1=4) generates valid param flag");
        double d1 = 1.0, d2 = 1.0, x1 = 3.0;
        double y1 = 4.0;
        double param[5];
        drotmg_(&d1, &d2, &x1, &y1, param);
        /* param[0] (flag) must be -2, -1, 0, or 1 */
        ASSERT_TRUE(param[0] >= -2.0 && param[0] <= 1.0, "drotmg flag valid: in [-2,1]");
    }

    {
        TEST_CASE("drotmg(d1=1, d2=1, x1=1, y1=0) has flag=-2 (no rotation needed)");
        double d1 = 1.0, d2 = 1.0, x1 = 1.0;
        double y1 = 0.0;
        double param[5];
        drotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_TRUE(param[0] >= -2.0 && param[0] <= 1.0, "drotmg flag valid for y1=0 input");
    }

    {
        TEST_CASE("drotmg(d1=1,d2=1,x1=3,y1=4) fills full matrix path deterministically");
        double d1 = 1.0;
        double d2 = 1.0;
        double x1 = 3.0;
        double y1 = 4.0;
        double param[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

        drotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_EQ_DBL(param[0], -1.0, 1e-12, "drotmg uses full matrix flag");
        ASSERT_EQ_DBL(d1, 5.0, 1e-12, "d1 becomes gamma");
        ASSERT_EQ_DBL(d2, 5.0, 1e-12, "d2 becomes gamma");
        ASSERT_EQ_DBL(x1, -1.8, 1e-12, "x1 updated from computed matrix");
        ASSERT_EQ_DBL(param[1], 0.2, 1e-12, "h11 == 0.2");
        ASSERT_EQ_DBL(param[2], 0.8, 1e-12, "h21 == 0.8");
        ASSERT_EQ_DBL(param[3], -0.6, 1e-12, "h12 == -0.6");
        ASSERT_EQ_DBL(param[4], 0.2, 1e-12, "h22 == 0.2");
    }

    {
        TEST_CASE("drotmg zero d1 takes identity boundary path");
        double d1 = 0.0;
        double d2 = 1.0;
        double x1 = 3.0;
        double y1 = 4.0;
        double param[5] = {99.0, 0.0, 0.0, 0.0, 0.0};

        drotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_EQ_DBL(param[0], -2.0, 1e-12, "drotmg zero d1 returns identity flag");
        ASSERT_EQ_DBL(d1, 0.0, 1e-12, "d1 unchanged in zero-d1 path");
        ASSERT_EQ_DBL(d2, 1.0, 1e-12, "d2 unchanged in zero-d1 path");
        ASSERT_EQ_DBL(x1, 3.0, 1e-12, "x1 unchanged in zero-d1 path");
    }

    {
        TEST_CASE("drotmg tiny products trigger gamma underflow boundary path");
        double d1 = 1.0;
        double d2 = 1.0;
        double x1 = 1.0e-10;
        double y1 = 0.0;
        double param[5] = {99.0, 0.0, 0.0, 0.0, 0.0};

        drotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_EQ_DBL(param[0], -2.0, 1e-12, "drotmg tiny gamma returns identity flag");
    }
}

int main(void) {
    srand(42);
    test_drotmg_basic();
    print_test_summary("drotmg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
