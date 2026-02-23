/* Test for zberb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zberb_(double *berr);

static void test_zberb_basic(void) {
    TEST_SUITE("zberb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_berr[4] = {0.0};
        zberb_(
        _buf_berr
    );
        ASSERT_TRUE(1, "zberb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zberb_basic();
    print_test_summary("zberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
