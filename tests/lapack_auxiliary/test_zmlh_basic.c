/* Test for zmlh_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zmlh_(int *m, int *n, double *tau_re, double *tau_im, double *v, int *ldv, double *c, int *ldc);

static void test_zmlh_basic(void) {
    TEST_SUITE("zmlh_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_tau_re[4] = {0.0};
    static double _buf_tau_im[4] = {0.0};
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
        zmlh_(
        &_p_m,
        &_p_n,
        _buf_tau_re,
        _buf_tau_im,
        _buf_v,
        &_p_ldv,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "zmlh_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zmlh_basic();
    print_test_summary("zmlh_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
