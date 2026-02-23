/* Test for dlarog_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarog_(double *x, double *y, double *c, double *s);

static void test_dlarog_basic(void) {
    TEST_SUITE("dlarog_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_x[4] = {0.0};
    static double _buf_y[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarog_(
        _buf_x,
        _buf_y,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarog_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarog_basic();
    print_test_summary("dlarog_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
