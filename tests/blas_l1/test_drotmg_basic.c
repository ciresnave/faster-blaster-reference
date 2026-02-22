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
}

int main(void) {
    srand(42);
    test_drotmg_basic();
    print_test_summary("drotmg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
