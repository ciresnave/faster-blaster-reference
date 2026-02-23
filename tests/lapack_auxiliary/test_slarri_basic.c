/* Test for slarri_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarri_(int *n, float *d, float *l, float *ld2, int *ifirst, int *ilast, float *w, float *wgap, float *werr, float *tol, int *nsplit, int *isplit, int *m, float *wk, float *wkq, float *work, int *iwork, int *info);

static void test_slarri_basic(void) {
    TEST_SUITE("slarri_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_l[4] = {0.0f};
    static float _buf_ld2[4] = {0.0f};
    int _p_ifirst = 0;
    int _p_ilast = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_wgap[4] = {0.0f};
    static float _buf_werr[4] = {0.0f};
    static float _buf_tol[4] = {0.0f};
    int _p_nsplit = 0;
    int _p_isplit = 0;
    int _p_m = 0;
    static float _buf_wk[4] = {0.0f};
    static float _buf_wkq[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        slarri_(
        &_p_n,
        _buf_d,
        _buf_l,
        _buf_ld2,
        &_p_ifirst,
        &_p_ilast,
        _buf_w,
        _buf_wgap,
        _buf_werr,
        _buf_tol,
        &_p_nsplit,
        &_p_isplit,
        &_p_m,
        _buf_wk,
        _buf_wkq,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "slarri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarri_basic();
    print_test_summary("slarri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
