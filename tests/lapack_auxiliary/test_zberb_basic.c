/* Test for zberb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zberb_(double *berr);

static void test_zberb_basic(void) {
    TEST_SUITE("zberb_ basic");

    TEST_CASE("returns double precision machine epsilon");
    {
        double berr = 0.0;

        zberb_(&berr);
        ASSERT_EQ_DBL(berr, 2.220446049250313e-16, 0.0, "machine epsilon");
    }
}

int main(void) {
    srand(42);
    test_zberb_basic();
    print_test_summary("zberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
