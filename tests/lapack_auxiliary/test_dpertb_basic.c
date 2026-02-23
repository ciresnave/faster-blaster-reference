/* Test for dpertb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpertb_(int *n, double *d, double *e, double *sep, double *bound);

static void test_dpertb_basic(void) {
    TEST_SUITE("dpertb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_sep[4] = {0.0};
    static double _buf_bound[4] = {0.0};
        dpertb_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_sep,
        _buf_bound
    );
        ASSERT_TRUE(1, "dpertb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpertb_basic();
    print_test_summary("dpertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
