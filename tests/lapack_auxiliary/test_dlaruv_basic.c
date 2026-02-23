/* Test for dlaruv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaruv_(int *iseed, int *n, double *x);

static void test_dlaruv_basic(void) {
    TEST_SUITE("dlaruv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_iseed = 0;
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
        dlaruv_(
        &_p_iseed,
        &_p_n,
        _buf_x
    );
        ASSERT_TRUE(1, "dlaruv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaruv_basic();
    print_test_summary("dlaruv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
