/* Test for dlarrx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarrx_(double *d0, double *d1, double *d2, double *e0, double *e1, double *pivmin, double *atol, double *btol, double *wl, double *wu, int *itmax, int *iter, double *werr, double *work, int *iwork, int *info);

static void test_dlarrx_basic(void) {
    TEST_SUITE("dlarrx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_d0[4] = {0.0};
    static double _buf_d1[4] = {0.0};
    static double _buf_d2[4] = {0.0};
    static double _buf_e0[4] = {0.0};
    static double _buf_e1[4] = {0.0};
    static double _buf_pivmin[4] = {0.0};
    static double _buf_atol[4] = {0.0};
    static double _buf_btol[4] = {0.0};
    static double _buf_wl[4] = {0.0};
    static double _buf_wu[4] = {0.0};
    int _p_itmax = 0;
    int _p_iter = 0;
    static double _buf_werr[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dlarrx_(
        _buf_d0,
        _buf_d1,
        _buf_d2,
        _buf_e0,
        _buf_e1,
        _buf_pivmin,
        _buf_atol,
        _buf_btol,
        _buf_wl,
        _buf_wu,
        &_p_itmax,
        &_p_iter,
        _buf_werr,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dlarrx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarrx_basic();
    print_test_summary("dlarrx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
