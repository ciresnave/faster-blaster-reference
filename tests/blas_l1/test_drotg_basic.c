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
}

int main(void) {
    srand(42);
    test_drotg_basic();
    print_test_summary("drotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
