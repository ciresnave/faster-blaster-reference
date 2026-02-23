/* Test for zmlr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zmlr_(int *m, int *n, double *tau_re, double *tau_im, double *v, int *ldv, double *c, int *ldc);

static void test_zmlr_basic(void) {
    TEST_SUITE("zmlr_ basic");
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
        zmlr_(
        &_p_m,
        &_p_n,
        _buf_tau_re,
        _buf_tau_im,
        _buf_v,
        &_p_ldv,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "zmlr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zmlr_basic();
    print_test_summary("zmlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
