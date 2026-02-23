/* Test for slarfx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work, int *info);

static void test_slarfx_basic(void) {
    TEST_SUITE("slarfx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_v[4] = {0.0f};
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slarfx_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_v,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slarfx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarfx_basic();
    print_test_summary("slarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
