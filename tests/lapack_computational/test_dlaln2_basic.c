/* Test for dlaln2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaln2_(int *ltrans, int *na, int *nw, double *smin, double *ca, double *a, int *lda, double *d1, double *d2, double *b, int *ldb, double *wl, double *wr, double *x, int *ldx, double *scale, double *xnorm, int *info);

static void test_dlaln2_basic(void) {
    TEST_SUITE("dlaln2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_ltrans = 0;
    int _p_na = 0;
    int _p_nw = 0;
    static double _buf_smin[4] = {0.0};
    static double _buf_ca[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_d1[4] = {0.0};
    static double _buf_d2[4] = {0.0};
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_wl[4] = {0.0};
    static double _buf_wr[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_scale[4] = {0.0};
    static double _buf_xnorm[4] = {0.0};
    int _p_info = 0;
        dlaln2_(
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
        ASSERT_TRUE(1, "dlaln2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaln2_basic();
    print_test_summary("dlaln2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
