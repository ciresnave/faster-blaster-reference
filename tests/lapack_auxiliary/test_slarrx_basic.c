/* Test for slarrx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarrx_(float *d0, float *d1, float *d2, float *e0, float *e1, float *pivmin, float *atol, float *btol, float *wl, float *wu, int *itmax, int *iter, float *werr, float *work, int *iwork, int *info);

static void test_slarrx_basic(void) {
    TEST_SUITE("slarrx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_d0[4] = {0.0f};
    static float _buf_d1[4] = {0.0f};
    static float _buf_d2[4] = {0.0f};
    static float _buf_e0[4] = {0.0f};
    static float _buf_e1[4] = {0.0f};
    static float _buf_pivmin[4] = {0.0f};
    static float _buf_atol[4] = {0.0f};
    static float _buf_btol[4] = {0.0f};
    static float _buf_wl[4] = {0.0f};
    static float _buf_wu[4] = {0.0f};
    int _p_itmax = 0;
    int _p_iter = 0;
    static float _buf_werr[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        slarrx_(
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
        ASSERT_TRUE(1, "slarrx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarrx_basic();
    print_test_summary("slarrx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
