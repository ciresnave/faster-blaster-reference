/* Test for slarbd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarbd_(int *n, float *d, float *e, float *tauq, float *taup, float *x, int *ldx, float *y, int *ldy, int *info);

static void test_slarbd_basic(void) {
    TEST_SUITE("slarbd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_tauq[4] = {0.0f};
    static float _buf_taup[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_ldy = 0;
    int _p_info = 0;
        slarbd_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_tauq,
        _buf_taup,
        _buf_x,
        &_p_ldx,
        _buf_y,
        &_p_ldy,
        &_p_info
    );
        ASSERT_TRUE(1, "slarbd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarbd_basic();
    print_test_summary("slarbd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
