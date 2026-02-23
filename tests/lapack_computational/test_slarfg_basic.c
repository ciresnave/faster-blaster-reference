/* Test for slarfg_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);

static void test_slarfg_basic(void) {
    TEST_SUITE("slarfg_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_tau[4] = {0.0f};
        slarfg_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx,
        _buf_tau
    );
        ASSERT_TRUE(1, "slarfg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarfg_basic();
    print_test_summary("slarfg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
