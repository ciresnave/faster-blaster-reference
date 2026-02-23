/* Test for slaser_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaser_(int *m, int *n, int *nb, int *j1, float *alpha, float *beta, float *y, int *ldy, float *lh, int *ldlh, float *wh, int *ldwh, float *wk, int *ldwk);

static void test_slaser_basic(void) {
    TEST_SUITE("slaser_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nb = 0;
    int _p_j1 = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_beta[4] = {0.0f};
    static float _buf_y[4] = {0.0f};
    int _p_ldy = 0;
    static float _buf_lh[4] = {0.0f};
    int _p_ldlh = 0;
    static float _buf_wh[4] = {0.0f};
    int _p_ldwh = 0;
    static float _buf_wk[4] = {0.0f};
    int _p_ldwk = 0;
        slaser_(
        &_p_m,
        &_p_n,
        &_p_nb,
        &_p_j1,
        _buf_alpha,
        _buf_beta,
        _buf_y,
        &_p_ldy,
        _buf_lh,
        &_p_ldlh,
        _buf_wh,
        &_p_ldwh,
        _buf_wk,
        &_p_ldwk
    );
        ASSERT_TRUE(1, "slaser_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaser_basic();
    print_test_summary("slaser_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
