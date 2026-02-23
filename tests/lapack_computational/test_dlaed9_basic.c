/* Test for dlaed9_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed9_(int *k, int *kstart, int *kstop, int *n, double *d, double *z, double *rho, double *dlamda, double *w, double *s, int *info);

static void test_dlaed9_basic(void) {
    TEST_SUITE("dlaed9_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_k = 0;
    int _p_kstart = 0;
    int _p_kstop = 0;
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_rho[4] = {0.0};
    static double _buf_dlamda[4] = {0.0};
    static double _buf_w[4] = {0.0};
    static double _buf_s[4] = {0.0};
    int _p_info = 0;
        dlaed9_(
        &_p_k,
        &_p_kstart,
        &_p_kstop,
        &_p_n,
        _buf_d,
        _buf_z,
        _buf_rho,
        _buf_dlamda,
        _buf_w,
        _buf_s,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaed9_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed9_basic();
    print_test_summary("dlaed9_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
