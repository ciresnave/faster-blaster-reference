/* Test for dlahv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahv_(int *n, double *x, double *tau, double *c, double *s);

static void test_dlahv_basic(void) {
    TEST_SUITE("dlahv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlahv_(
        &_p_n,
        _buf_x,
        _buf_tau,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlahv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahv_basic();
    print_test_summary("dlahv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
