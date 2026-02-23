/* Test for dlarfx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work, int *info);

static void test_dlarfx_basic(void) {
    TEST_SUITE("dlarfx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_v[4] = {0.0};
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlarfx_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_v,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dlarfx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarfx_basic();
    print_test_summary("dlarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
