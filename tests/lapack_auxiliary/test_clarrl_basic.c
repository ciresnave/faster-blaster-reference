/* Test for clarrl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clarrl_(int *n, float *d, int *dld, int *index, float *wl, float *wu, int *iblock, int *isplit, int *m, float *w, float *werr, float *wgap, int *ienv, float *pivmin, float *wiggle, float *mingap, float *scale, float *atoli, int *ioff, int *gers, float *sdiam);

static void test_clarrl_basic(void) {
    TEST_SUITE("clarrl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    int _p_dld = 0;
    int _p_index = 0;
    static float _buf_wl[4] = {0.0f};
    static float _buf_wu[4] = {0.0f};
    int _p_iblock = 0;
    int _p_isplit = 0;
    int _p_m = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_werr[4] = {0.0f};
    static float _buf_wgap[4] = {0.0f};
    int _p_ienv = 0;
    static float _buf_pivmin[4] = {0.0f};
    static float _buf_wiggle[4] = {0.0f};
    static float _buf_mingap[4] = {0.0f};
    static float _buf_scale[4] = {0.0f};
    static float _buf_atoli[4] = {0.0f};
    int _p_ioff = 0;
    int _p_gers = 0;
    static float _buf_sdiam[4] = {0.0f};
        clarrl_(
        &_p_n,
        _buf_d,
        &_p_dld,
        &_p_index,
        _buf_wl,
        _buf_wu,
        &_p_iblock,
        &_p_isplit,
        &_p_m,
        _buf_w,
        _buf_werr,
        _buf_wgap,
        &_p_ienv,
        _buf_pivmin,
        _buf_wiggle,
        _buf_mingap,
        _buf_scale,
        _buf_atoli,
        &_p_ioff,
        &_p_gers,
        _buf_sdiam
    );
        ASSERT_TRUE(1, "clarrl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clarrl_basic();
    print_test_summary("clarrl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
