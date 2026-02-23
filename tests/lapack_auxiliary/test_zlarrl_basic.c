/* Test for zlarrl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlarrl_(int *n, float *d, float *l, float *ld, float *lld, int *ifirst, int *ilast, int *w, int *wend, float *sigma, float *dplus, float *lplus, float *work, int *iwork, int *info);

static void test_zlarrl_basic(void) {
    TEST_SUITE("zlarrl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_l[4] = {0.0f};
    static float _buf_ld[4] = {0.0f};
    static float _buf_lld[4] = {0.0f};
    int _p_ifirst = 0;
    int _p_ilast = 0;
    int _p_w = 0;
    int _p_wend = 0;
    static float _buf_sigma[4] = {0.0f};
    static float _buf_dplus[4] = {0.0f};
    static float _buf_lplus[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        zlarrl_(
        &_p_n,
        _buf_d,
        _buf_l,
        _buf_ld,
        _buf_lld,
        &_p_ifirst,
        &_p_ilast,
        &_p_w,
        &_p_wend,
        _buf_sigma,
        _buf_dplus,
        _buf_lplus,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zlarrl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlarrl_basic();
    print_test_summary("zlarrl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
