/* Test for dlahy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahy_(int *n, double *tau, double *c, double *x, int *ldx, double *h, int *ldh, int *info);

static void test_dlahy_basic(void) {
    TEST_SUITE("dlahy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_h[4] = {0.0};
    int _p_ldh = 0;
    int _p_info = 0;
        dlahy_(
        &_p_n,
        _buf_tau,
        _buf_c,
        _buf_x,
        &_p_ldx,
        _buf_h,
        &_p_ldh,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahy_basic();
    print_test_summary("dlahy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
