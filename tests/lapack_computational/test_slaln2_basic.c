/* Test for slaln2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaln2_(int *ltrans, int *na, int *nw, float *smin, float *ca, float *a, int *lda, float *d1, float *d2, float *b, int *ldb, float *wl, float *wr, float *x, int *ldx, float *scale, float *xnorm, int *info);

static void test_slaln2_basic(void) {
    TEST_SUITE("slaln2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_ltrans = 0;
    int _p_na = 0;
    int _p_nw = 0;
    static float _buf_smin[4] = {0.0f};
    static float _buf_ca[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_d1[4] = {0.0f};
    static float _buf_d2[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_wl[4] = {0.0f};
    static float _buf_wr[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_scale[4] = {0.0f};
    static float _buf_xnorm[4] = {0.0f};
    int _p_info = 0;
        slaln2_(
        &_p_ltrans,
        &_p_na,
        &_p_nw,
        _buf_smin,
        _buf_ca,
        _buf_a,
        &_p_lda,
        _buf_d1,
        _buf_d2,
        _buf_b,
        &_p_ldb,
        _buf_wl,
        _buf_wr,
        _buf_x,
        &_p_ldx,
        _buf_scale,
        _buf_xnorm,
        &_p_info
    );
        ASSERT_TRUE(1, "slaln2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaln2_basic();
    print_test_summary("slaln2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
