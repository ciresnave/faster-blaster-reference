/* Individual test for drotg_ (generate double Givens rotation parameters) */
#include "../test_common.h"
#include <stdio.h>

extern void drotg_(double *da, double *db, double *c, double *s);

static void test_drotg_basic(void) {
    TEST_SUITE("drotg_ basic");

    {
        TEST_CASE("drotg(a=3, b=4) -> r=5, c=0.6, s=0.8");
        double da = 3.0, db = 4.0, c, s;
        drotg_(&da, &db, &c, &s);
        ASSERT_EQ_DBL(da, 5.0, 1e-12, "r == 5.0");
        ASSERT_EQ_DBL(c, 0.6, 1e-12, "c == 0.6");
        ASSERT_EQ_DBL(s, 0.8, 1e-12, "s == 0.8");
    }

    {
        TEST_CASE("drotg(a=0, b=0) -> c=1, s=0");
        double da = 0.0, db = 0.0, c, s;
        drotg_(&da, &db, &c, &s);
        ASSERT_EQ_DBL(c, 1.0, 1e-12, "c == 1.0 when a=b=0");
        ASSERT_EQ_DBL(s, 0.0, 1e-12, "s == 0.0 when a=b=0");
    }

    {
        TEST_CASE("zero second input returns identity rotation and absolute first magnitude");
        double da = -3.0;
        double db = 0.0;
        double c = -1.0;
        double s = -1.0;

        drotg_(&da, &db, &c, &s);
        ASSERT_EQ_DBL(da, 3.0, 1e-12, "r == |a| when b=0");
        ASSERT_EQ_DBL(db, 0.0, 1e-12, "z == 0 when b=0");
        ASSERT_EQ_DBL(c, 1.0, 1e-12, "c == 1 when b=0");
        ASSERT_EQ_DBL(s, 0.0, 1e-12, "s == 0 when b=0");
    }

    {
        TEST_CASE("zero first input with negative second input returns negative sine");
        double da = 0.0;
        double db = -5.0;
        double c = 2.0;
        double s = 2.0;

        drotg_(&da, &db, &c, &s);
        ASSERT_EQ_DBL(da, 5.0, 1e-12, "r == |b| when a=0");
        ASSERT_EQ_DBL(db, 1.0, 1e-12, "z == 1 when a=0 branch is taken");
        ASSERT_EQ_DBL(c, 0.0, 1e-12, "c == 0 when a=0");
        ASSERT_EQ_DBL(s, -1.0, 1e-12, "s == -1 when b is negative");
    }

    {
        TEST_CASE("larger second magnitude with negative first input uses g-dominant branch");
        double da = -3.0;
        double db = 4.0;
        double c = 0.0;
        double s = 0.0;

        drotg_(&da, &db, &c, &s);
        ASSERT_EQ_DBL(da, 5.0, 1e-12, "r == 5 in g-dominant branch");
        ASSERT_EQ_DBL(db, -0.8, 1e-12, "z == -s when a is negative in g-dominant branch");
        ASSERT_EQ_DBL(c, -0.6, 1e-12, "c == -0.6 in g-dominant branch");
        ASSERT_EQ_DBL(s, 0.8, 1e-12, "s == 0.8 in g-dominant branch");
    }
}

int main(void) {
    srand(42);
    test_drotg_basic();
    print_test_summary("drotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
